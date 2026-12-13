use super::{source::{Header, ReadData, Tags, invalid}, traverse, Options};
use std::{env, fs, io::{self, BufRead, BufReader, Read}, path::{Path,PathBuf}, process::{Command,Stdio}};

struct Comparison<R> { oracle:R, index:u64 }

impl<R:Read> Comparison<R> {
    fn next(&mut self)->io::Result<Vec<u8>> {
        let mut len=[0;4]; self.oracle.read_exact(&mut len)?;
        let n=u32::from_be_bytes(len) as u64;
        let mut value=Vec::new(); (&mut self.oracle).take(n).read_to_end(&mut value)?;
        if value.len() as u64 != n {return Err(invalid("truncated oracle frame"));}
        Ok(value)
    }
    fn field(&mut self, field:&str, value:impl AsRef<[u8]>)->io::Result<()> {
        if self.next()? != value.as_ref() {
            return Err(io::Error::other(format!("record {}: mismatch in {field}",self.index)));
        }
        Ok(())
    }
    fn tags(&mut self,tags:&Tags,aux:bool)->io::Result<()> {
        let keys=tags.keys().map(|k|String::from_utf8_lossy(k)).collect::<Vec<_>>().join(",");
        let expected=self.next()?;
        if keys.as_bytes()!=expected {
            return Err(io::Error::other(format!("record {}: tag keys differ: HTSJDK [{}], Rust [{}]",
                self.index,String::from_utf8_lossy(&expected),keys)));
        }
        for (k,v) in tags {
            let field=String::from_utf8_lossy(k);
            if aux {self.field(&field,logical_value(v)?)?;} else {self.field(&field,v)?;}
        }
        Ok(())
    }
    fn header(&mut self,header:&Header)->io::Result<()> {
        self.field("sequence dictionary count",header.seqs.len().to_string())?;
        for (name,len,tags) in &header.seqs {
            self.field("contig name",name)?; self.field("contig length",len.to_string())?; self.tags(tags,false)?;
        }
        self.field("read group count",header.groups.len().to_string())?;
        for (name,tags) in &header.groups { self.field("RG ID",name)?; self.tags(tags,false)?; }
        Ok(())
    }
    fn read(&mut self,r:&ReadData,h:&Header)->io::Result<()> {
        self.index+=1;
        self.field("record order", self.index.to_string())?;
        self.field("QNAME",&r.name)?;self.field("flags",r.flags.to_string())?;
        self.field("reference ID",r.ref_id.to_string())?;self.field("RNAME",&r.reference)?;
        self.field("POS",r.start.to_string())?;self.field("MAPQ",r.mapq.to_string())?;
        self.field("mate ID",r.mate_id.to_string())?;self.field("RNEXT",&r.mate_reference)?;
        self.field("PNEXT",r.mate_start.to_string())?;self.field("TLEN",r.tlen.to_string())?;
        let cigar=if r.cigar.is_empty() {"*".into()} else {
            r.cigar.iter().map(|(n,op)|format!("{n}{}",char::from(*op))).collect::<String>()
        };
        self.field("CIGAR",cigar)?;self.field("raw sequence",&r.bases)?;
        self.field("raw Phred qualities",&r.qualities)?; self.tags(&r.tags,true)?;
        self.field("WellformedReadFilter",crate::wellformed_read_filter::test(r,h)?.to_string())
    }
}
fn logical_value(v:&[u8])->io::Result<Vec<u8>> {
    match v {
        [t @ (b'Z'|b'H'|b'A'),s @ ..] => {let mut f=vec![*t,b':'];f.extend(s);Ok(f)}
        [b'i',s @ ..]=>Ok(format!("i:{}",i64::from_be_bytes(s.try_into().map_err(|_|invalid("bad integer width"))?)).into_bytes()),
        [b'f',s @ ..]=>Ok(format!("f:{}",u32::from_be_bytes(s.try_into().map_err(|_|invalid("bad float width"))?)).into_bytes()),
        [b'B',t,s @ ..]=>{
            let data=match t {
                b'c'=>s.iter().map(|b|(*b as i8).to_string()).collect::<Vec<_>>(),
                b'C'=>s.iter().map(ToString::to_string).collect(),
                b's'=>s.as_chunks::<2>().0.iter().map(|x|i16::from_be_bytes(*x).to_string()).collect(),
                b'S'=>s.as_chunks::<2>().0.iter().map(|x|u16::from_be_bytes(*x).to_string()).collect(),
                b'i'=>s.as_chunks::<4>().0.iter().map(|x|i32::from_be_bytes(*x).to_string()).collect(),
                b'I'|b'f'=>s.as_chunks::<4>().0.iter().map(|x|u32::from_be_bytes(*x).to_string()).collect(),
                _=>return Err(invalid("bad array subtype")),
            };
            Ok(format!("B:{}:{}",char::from(*t),data.join(",")).into_bytes())
        }
        _=>Err(invalid("bad optional value")),
    }
}

fn one_file(path:&Path, reference:Option<&str>, java:&Path, classpath:&std::ffi::OsStr)->Result<u64,String>{
    let mut child=Command::new(java).arg("-cp").arg(classpath)
        .arg("org.broadinstitute.hellbender.engine.ReadRecordOracle").arg(path).arg(reference.unwrap_or(""))
        .stdout(Stdio::piped()).spawn().map_err(|e|e.to_string())?;
    let mut compare=Comparison{oracle:BufReader::new(child.stdout.take().unwrap()),index:0};
    let options=Options{reference,disable_all:true,..Options::default()};
    let result=(|| -> io::Result<()> {
        let header=traverse(&options,path,None)?;
        compare.header(&header)?;
        traverse(&options,path,Some(&mut |r,h,_| compare.read(r,h)))?;
        compare.field("end-of-stream","END")?;
        if !compare.oracle.fill_buf()?.is_empty() {return Err(invalid("extra oracle records"));}
        Ok(())
    })();
    let count=compare.index;
    if result.is_err() {let _=child.kill();}
    drop(compare);
    let status=child.wait().map_err(|e|e.to_string())?;
    result.map_err(|e|e.to_string())?;
    if !status.success() || count==0 {return Err(format!("Java oracle exit {status}; records {count}"));}
    Ok(count)
}

#[test]
#[ignore="requires measured WGS and RNA in SAM, BAM, CRAM 2.1/3.0, JDK and official GATK 4.7.0.0 jar"]
fn real_htsjdk_read_records() {
    let data=PathBuf::from(env::var_os("RUGATK_READ_TEST_DIR").expect("set RUGATK_READ_TEST_DIR"));
    let java=PathBuf::from(env::var_os("JAVA").unwrap_or_else(||"java".into()));
    let jar=PathBuf::from(env::var_os("GATK_JAR").expect("set GATK_JAR"));
    let dir=env::temp_dir().join(format!("rugatk-record-oracle-{}",std::process::id()));
    fs::create_dir(&dir).unwrap();
    let source=Path::new(env!("CARGO_MANIFEST_DIR")).join("src/test/java/org/broadinstitute/hellbender/engine/ReadRecordOracle.java");
    assert!(Command::new(java.with_file_name("javac")).arg("-cp").arg(&jar).arg("-d").arg(&dir).arg(source).status().unwrap().success());
    let classpath=env::join_paths([&jar,&dir]).unwrap();
    let reference=data.join("reference.fasta");let mut failed=Vec::new();
    for sample in ["NA12878","NA12878.RNAseq"] {
        for extension in ["sam","bam","cram","v21.cram"] {
            let name=format!("{sample}.{extension}");
            let reference=extension.ends_with("cram").then(||reference.to_str().unwrap());
            match one_file(&data.join(&name),reference,&java,&classpath){
                Ok(n)=>println!("{name}: {n} ordered records and header matched"),
                Err(e)=>{println!("{name}: {e}");failed.push(name);}
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();assert!(failed.is_empty(),"record differences in {failed:?}");
}
