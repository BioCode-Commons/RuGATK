//! Coordinate-sorted synthetic BAM fixtures backed by RuHTSJDK.
use crate::artificial_read_iterator::artificial_record;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMFileWriterFactory, SAMReadGroupRecord, SAMRecord, SAMSequenceDictionary,
    SAMSequenceRecord, SAMTagValue, SortOrder,
};
use std::{
    fmt,
    path::{Path, PathBuf},
    sync::Arc,
};

pub struct ArtificialBAMBuilder {
    dictionary: SAMSequenceDictionary,
    header: Arc<SAMFileHeader>,
    samples: Vec<String>,
    per_locus: i32,
    n_loci: i32,
    skip: i32,
    start: i32,
    length: i32,
    cache: Option<Vec<SAMRecord>>,
}
fn positive(field: &str, n: i32) -> Result<i32, String> {
    if n <= 0 {
        Err(format!("{field} should be positive but was {n}"))
    } else {
        Ok(n)
    }
}
impl ArtificialBAMBuilder {
    pub fn new(per_locus: i32, n_loci: i32) -> Result<Self, String> {
        let mut dict = SAMSequenceDictionary::new();
        dict.addSequence(SAMSequenceRecord::new("1", 1_000_000).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        Self::with_dictionary(dict, per_locus, n_loci)
    }
    pub fn with_dictionary(
        dictionary: SAMSequenceDictionary,
        per_locus: i32,
        n_loci: i32,
    ) -> Result<Self, String> {
        let mut b = Self {
            dictionary,
            header: Arc::new(SAMFileHeader::new()),
            samples: vec![],
            per_locus: positive("nReadsPerLocus", per_locus)?,
            n_loci: positive("nLoci", n_loci)?,
            skip: 0,
            start: 1,
            length: 10,
            cache: None,
        };
        b.create_and_set_header(1)?;
        Ok(b)
    }
    pub fn create_and_set_header(&mut self, n: i32) -> Result<&mut Self, String> {
        positive("nSamples", n)?;
        let mut header = SAMFileHeader::new();
        header.setSortOrder(SortOrder::coordinate);
        header.setSequenceDictionary(self.dictionary.clone());
        let mut samples = Vec::new();
        for i in 0..n {
            let mut group = SAMReadGroupRecord::new(format!("rg{i}"));
            let sample = format!("sample{i}");
            group.setSample(Some(&sample));
            group.setPlatform(Some("ILLUMINA"));
            header.addReadGroup(group)?;
            samples.push(sample);
        }
        self.samples = samples;
        Ok(self.set_header(Arc::new(header)))
    }
    pub fn set_header(&mut self, header: Arc<SAMFileHeader>) -> &mut Self {
        self.header = header;
        self.cache = None;
        self
    }
    pub fn header(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn samples(&self) -> &[String] {
        &self.samples
    }
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }
    pub fn n_reads_per_locus(&self) -> i32 {
        self.per_locus
    }
    pub fn n_loci(&self) -> i32 {
        self.n_loci
    }
    pub fn skip_n_loci(&self) -> i32 {
        self.skip
    }
    pub fn alignment_start(&self) -> i32 {
        self.start
    }
    pub fn read_length(&self) -> i32 {
        self.length
    }
    /// The upstream builder is dictionary-backed and has no indexed reference.
    pub fn reference(&self) -> Option<&Path> {
        None
    }
    pub fn set_skip_n_loci(&mut self, n: i32) -> Result<&mut Self, String> {
        if n < 0 {
            return Err(format!("skipNLoci should be non-negative but was {n}"));
        }
        self.skip = n;
        self.cache = None;
        Ok(self)
    }
    pub fn set_alignment_start(&mut self, n: i32) -> Result<&mut Self, String> {
        self.start = positive("alignmentStart", n)?;
        self.cache = None;
        Ok(self)
    }
    pub fn set_read_length(&mut self, n: i32) -> Result<&mut Self, String> {
        self.length = positive("readLength", n)?;
        self.cache = None;
        Ok(self)
    }
    pub fn alignment_end(&self) -> i32 {
        self.start
            .wrapping_add(self.n_loci.wrapping_mul(self.skip.wrapping_add(1)))
            .wrapping_add(self.length)
    }
    pub fn expected_number_of_reads(&self) -> i32 {
        self.n_loci
            .wrapping_mul(self.per_locus)
            .wrapping_mul(self.header.getReadGroups().len() as i32)
    }
    pub fn make_reads(&mut self) -> Result<&[SAMRecord], String> {
        if self.cache.is_none() {
            let mut reads = Vec::new();
            let count = usize::try_from(self.n_loci)
                .ok()
                .and_then(|n| n.checked_mul(self.per_locus as usize))
                .and_then(|n| n.checked_mul(self.header.getReadGroups().len()))
                .ok_or("Read count overflow")?;
            reads.try_reserve_exact(count).map_err(|e| e.to_string())?;
            for i in 0..self.n_loci {
                let offset = i.wrapping_mul(self.skip.wrapping_add(1));
                let start = self.start.wrapping_add(offset);
                for j in 0..self.per_locus {
                    for rg in self.header.getReadGroups() {
                        let id = rg.getId().ok_or("Missing read group ID")?;
                        let name = format!("read.{offset}.{j}.{id}");
                        let mut read = artificial_record(
                            self.header.clone(),
                            &name,
                            0,
                            start,
                            self.length as usize,
                        )?;
                        read.setAttribute("RG", SAMTagValue::String(id.to_owned()))
                            .map_err(|e| e.to_string())?;
                        reads.push(read);
                    }
                }
            }
            self.cache = Some(reads);
        }
        Ok(self.cache.as_deref().unwrap())
    }
    pub fn make_bam_file(&mut self, output: impl AsRef<Path>) -> Result<PathBuf, String> {
        let path = output.as_ref();
        let header = self.header.clone();
        let reads = self.make_reads()?;
        let mut writer = SAMFileWriterFactory::new()
            .setCreateIndex(true)
            .makeBAMWriter(header, false, path)
            .map_err(|e| e.to_string())?;
        for read in reads {
            writer
                .addAlignment(read.clone())
                .map_err(|e| e.to_string())?;
        }
        writer.close().map_err(|e| e.to_string())?;
        Ok(path.to_owned())
    }
    pub fn make_temporary_bam_file(&mut self) -> Result<PathBuf, String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static ID: AtomicU64 = AtomicU64::new(0);
        loop {
            let id = ID.fetch_add(1, Ordering::Relaxed);
            let dir = std::env::temp_dir().join(format!("tempBAM-{}-{id}", std::process::id()));
            let mut opt = std::fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                opt.mode(0o700);
            }
            match opt.create(&dir) {
                Ok(()) => return self.make_bam_file(dir.join("tempBAM.bam")),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e.to_string()),
            }
        }
    }
}
impl fmt::Display for ArtificialBAMBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f,"ArtificialBAMBuilder{{samples=[{}], readLength={}, alignmentStart={}, skipNLoci={}, nLoci={}, nReadsPerLocus={}}}",self.samples.join(", "),self.length,self.start,self.skip,self.n_loci,self.per_locus)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn artificial_builder_mutation_and_order() {
        assert!(ArtificialBAMBuilder::new(-1, 1).is_err());
        assert!(ArtificialBAMBuilder::new(1, 0).is_err());
        let mut b = ArtificialBAMBuilder::new(2, 3).unwrap();
        assert_eq!(b.make_reads().unwrap().len(), 6);
        b.create_and_set_header(2)
            .unwrap()
            .set_skip_n_loci(3)
            .unwrap()
            .set_alignment_start(11)
            .unwrap()
            .set_read_length(7)
            .unwrap();
        assert_eq!(b.expected_number_of_reads(), 12);
        assert_eq!(b.alignment_end(), 30);
        let reads = b.make_reads().unwrap();
        assert_eq!(reads.len(), 12);
        assert_eq!(reads[5].getReadName(), Some("read.4.0.rg1"));
        assert_eq!(reads[5].getAlignmentStart(), 15);
        assert_eq!(reads[5].getReadLength(), 7);
        assert_eq!(reads[5].getStringAttribute("RG").unwrap(), Some("rg1"));
        assert!(b.set_skip_n_loci(-1).is_err());
        assert!(b.set_read_length(0).is_err());
        assert!(b.create_and_set_header(0).is_err());
        assert_eq!(b.make_reads().unwrap().len(), 12);
    }
}
