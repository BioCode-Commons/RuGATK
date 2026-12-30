//! Custom PathSeq inputs retain Disq splits and raw headers independently.
use crate::{failure::{Failure,HtsResult}, reads_spark_source::ReadsSparkSource,
    spark_context_factory::LocalSparkContext, user_exception::UserException};
use ruhtsjdk::htsjdk::{io::{HtsPath,IOPath},samtools::{SAMFileHeader,SAMLineParser,SAMRecord,ValidationStringency}};
use std::{fs::File,io::BufReader,path::PathBuf,sync::Arc};
#[path = "../../bwa/SamTextPartitions.rs"]
mod sam_text_partitions;
#[path = "bam_spans.rs"]
mod bam_spans;

pub(super) struct Input {
    pub header: SAMFileHeader,
    pub recommended: i32,
    pub rdds: u32,
    path: HtsPath,
    source: Option<ReadsSparkSource>,
    workers: usize,
    split: i32,
    limit: u64,
    count: usize,
    sbi: Option<PathBuf>,
    policy: ValidationStringency,
    first: Option<Vec<Vec<SAMRecord>>>,
}
fn user(e: impl std::fmt::Display) -> Failure { UserException::new(e.to_string()) }

pub(super) fn open(path: Option<&str>, policy: ValidationStringency,
    context: &LocalSparkContext, split: i32, nio: bool, reducers: i32,
    warn: &mut impl FnMut(&str)) -> HtsResult<Option<Input>> {
    let Some(raw)=path else { return Ok(None) };
    if !crate::bucket_utils_native::fileExists(raw)? {
        warn(&format!("Could not find file {raw}. Skipping..."));
        return Ok(None);
    }
    let path=HtsPath::new(raw).map_err(user)?;
    // PSUtils computes this before the driver's explicit header read.
    let recommended=if reducers!=0 {reducers} else {
        1i32.wrapping_add((crate::bucket_utils_native::dirSize(&path)?/(10*1024*1024)) as i32)
    };
    // PathSeqScoreSpark supplies null reference to both original source calls.
    if path.isCram() { return Err(user("A reference is required for CRAM input")); }
    let source=ReadsSparkSource::withSource(&path,policy.name(),None,context.workers,split,None)?;
    let header=source.getInputHeader()?.tryClone().map_err(user)?;
    let local=path.toPath().map_err(user)?;
    let length=local.metadata().map_err(user)?.len();
    let (limit,count)=ReadsSparkSource::bamPartitionLayout(length,split,nio&&!path.isSam());
    let mut sbi=local.as_os_str().to_owned();sbi.push(".sbi");let sbi=PathBuf::from(sbi);
    let sbi=(path.isBam()&&sbi.is_file()).then_some(sbi);
    let header_rdds=if path.isSam(){3}else if sbi.is_some(){4}else{5};
    let rdds=2*header_rdds+2+4*u32::from(source.readNameGrouped)+1;
    let grouped=source.readNameGrouped;
    let mut input=Input{header,recommended,rdds,path,source:Some(source),workers:context.workers,split,limit,count,sbi,policy,first:None};
    // Query-group boundary discovery is an action during source construction,
    // before the driver checks the paired sort order or opens the taxonomy.
    if grouped {input.first=Some(input.read_partitions(true).map_err(super::driver::taskFailure)?);}
    Ok(Some(input))
}

/// Retain the original first-group list aliasing. The original modifies lists
/// that are also used to determine how many records to peel from each source
/// partition; a global regrouping would alter the exceptional multi-split case.
pub(super) fn repair_query_groups(partitions: Vec<Vec<SAMRecord>>) -> HtsResult<Vec<Vec<SAMRecord>>> {
    let mut first:Vec<Vec<SAMRecord>>=Vec::with_capacity(partitions.len()+1);
    for partition in &partitions {
        let name=partition.first().and_then(SAMRecord::getReadName);
        let mut group=Vec::new();
        for read in partition.iter().take_while(|r|r.getReadName()==name) {
            group.push(read.deepCopy().map_err(user)?);
        }
        first.push(group);
    }
    repair_with_first(partitions,first)
}
fn repair_with_first(partitions:Vec<Vec<SAMRecord>>,mut first:Vec<Vec<SAMRecord>>)->HtsResult<Vec<Vec<SAMRecord>>> {
    first.push(Vec::new());
    for shifted in (1..partitions.len()).rev() {
        let current=shifted+1;
        let Some(name)=first[current].first().and_then(|r|r.getReadName()).map(str::to_owned) else {continue};
        for previous in (1..current).rev() {
            if let Some(read)=first[previous].first() {
                if read.getReadName()==Some(name.as_str()) {
                    let moved=std::mem::take(&mut first[current]);first[previous].extend(moved);
                }
                break;
            }
        }
    }
    let sizes=first.iter().map(Vec::len).collect::<Vec<_>>();
    let mut result=Vec::with_capacity(partitions.len());
    for (id,partition) in partitions.into_iter().enumerate() {
        let skip=if id==0 {0}else{sizes[id]};
        let mut out=partition.into_iter().skip(skip).collect::<Vec<_>>();
        out.extend(std::mem::take(&mut first[id+1]));result.push(out);
    }
    Ok(result)
}

impl Input {
    pub fn partition_count(&self) -> usize { self.count }

    pub fn load(&mut self) -> HtsResult<Vec<Vec<SAMRecord>>> {
        let mut partitions=self.read_partitions(false)?;
        if let Some(first)=&self.first {
            let first=first.iter().map(|group|group.iter().map(|read|read.deepCopy().map_err(user)).collect::<HtsResult<Vec<_>>>()).collect::<HtsResult<Vec<_>>>()?;
            partitions=repair_with_first(partitions,first)?;
        }
        // PSUtils.primaryReads is fixed and runs after source boundary repair.
        for partition in &mut partitions {partition.retain(|read|!read.isSecondaryOrSupplementary());}
        Ok(partitions)
    }
    fn read_partitions(&mut self,first_only:bool)->HtsResult<Vec<Vec<SAMRecord>>> {
        // Spark actions re-evaluate the unpersisted input lineage. Reopen the
        // source for each action instead of retaining already tagged records.
        let mut source=match self.source.take() {
            Some(source)=>source,
            None=>ReadsSparkSource::withSource(&self.path,self.policy.name(),None,self.workers,self.split,None)?,
        };
        let mut partitions:Vec<Vec<SAMRecord>>=(0..self.count).map(|_|Vec::new()).collect();
        let mut finished=vec![false;self.count];
        fn add(partitions:&mut [Vec<SAMRecord>],finished:&mut [bool],first_only:bool,id:usize,read:SAMRecord) {
            if finished[id] {return;}
            if first_only && partitions[id].first().is_some_and(|first|first.getReadName()!=read.getReadName()) {
                finished[id]=true;return;
            }
            partitions[id].push(read);
        }
        if self.path.isSam() {
            let header=Arc::new(source.getInputHeader()?.tryClone().map_err(user)?);
            let parser=SAMLineParser::withStringency(header,self.policy);
            let input=File::open(self.path.toPath().map_err(user)?).map_err(user)?;
            let mut lines=sam_text_partitions::SamTextPartitions::new(BufReader::new(input),self.limit,self.count);
            while let Some((id,line))=lines.next_line().map_err(user)? {
                if line.starts_with('@') || finished[id] {continue;}
                let read=parser.parseLine(&line).map_err(|e|Failure(3,format!("{}: {e}",e.className())))?;
                add(&mut partitions,&mut finished,first_only,id,read);
            }
        } else {
            // Discover physical spans without validating every later record.
            // Reusing these same spans for full actions also preserves each
            // partition iterator's lookahead and record-number diagnostics.
            let spans=bam_spans::discover(&self.path.toPath().map_err(user)?,self.sbi.as_deref(),
                &self.header,self.limit,self.count)?;
            for (id,span) in spans.iter().enumerate() {
                if let Some(span)=span {
                    source.readBamSpanUntil(span,|read| {
                        add(&mut partitions,&mut finished,first_only,id,read);
                        Ok(!finished[id])
                    })?;
                }
            }
        }
        Ok(partitions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn read(name:&str)->SAMRecord {
        let parser=SAMLineParser::withStringency(Arc::new(SAMFileHeader::new()),ValidationStringency::SILENT);
        parser.parseLine(&format!("{name}\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI")).unwrap()
    }
    #[test]
    fn adjacent_boundary_pair_is_transferred_without_global_regrouping() {
        let partitions=vec![vec![read("a"),read("b")],vec![read("b"),read("c")]];
        let out=repair_query_groups(partitions).unwrap();
        let names=out.iter().map(|partition|partition.iter().map(|read|read.getReadName().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
        assert_eq!(names,vec![vec!["a","b","b"],vec!["c"]]);
    }
    #[test]
    fn multi_partition_group_retains_original_list_aliasing() {
        let partitions=vec![vec![read("a")],vec![read("a")],vec![read("a")]];
        let out=repair_query_groups(partitions).unwrap();
        // This is deliberately not a conservation assertion: the original
        // mutates the lists also used to decide how many reads to peel.
        assert_eq!(out.iter().map(Vec::len).collect::<Vec<_>>(),vec![3,0,1]);
    }
}
