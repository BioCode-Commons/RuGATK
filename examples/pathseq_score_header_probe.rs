use gatk_rs::{failure::Failure,pathseq_score_spark::joinBamHeaders,ps_scorer::{readTaxonomyDatabase,writeMissingReferenceAccessions}};
use ruhtsjdk::htsjdk::samtools::{SamReader,SamReaderFactory,ValidationStringency};
use std::path::Path;
fn main() {
    let args=std::env::args().collect::<Vec<_>>();
    let result=(||->Result<(),Failure> {
        let database=readTaxonomyDatabase(&args[1])?;
        let mut factory=SamReaderFactory::makeDefault();factory.setValidationStringency(ValidationStringency::SILENT);
        let mut headers=Vec::new();
        for path in [&args[2],&args[3]] {
            if path=="-" { headers.push(None); continue; }
            let mut reader=factory.openPath(Path::new(path)).map_err(|e|Failure(3,e.to_string()))?;
            let header=reader.getFileHeader().map(|header|header.tryClone()).transpose().map_err(|e|Failure(3,e.to_string()))?;
            reader.close().map_err(|e|Failure(3,e.to_string()))?;
            headers.push(header);
        }
        let right=headers.pop().unwrap();let left=headers.pop().unwrap();
        let header=joinBamHeaders(left,right)?;
        std::fs::write(format!("{}.sam",args[4]),header.getSAMString()).map_err(|e|Failure(3,e.to_string()))?;
        writeMissingReferenceAccessions(&format!("{}.warnings.txt",args[4]),Some(&header),&database,&mut |m|eprintln!("{m}"))
    })();
    if let Err(error)=result {eprintln!("PROBE_FAILURE_STATUS {}",error.0);eprintln!("{error}");std::process::exit(1);}
}
