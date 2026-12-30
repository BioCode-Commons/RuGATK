use gatk_rs::{failure::Failure,ps_scorer::*};
use ruhtsjdk::htsjdk::samtools::{SamReader,SamReaderFactory,ValidationStringency};
use std::{fs::File,io::Write,path::Path};
fn main() {
    let args=std::env::args().collect::<Vec<_>>();
    let result=(||->Result<(),Failure> {
        let database=readTaxonomyDatabase(&args[1])?;
        let mut factory=SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::SILENT);
        let mut reader=factory.openPath(Path::new(&args[2])).map_err(|e|Failure(3,e.to_string()))?;
        let header=reader.getSharedFileHeader().expect("input header");
        let records=reader.iterator().map_err(|e|Failure(3,e.to_string()))?
            .map(|r|r.map_err(|e|Failure(3,e.to_string()))).collect::<Result<Vec<_>,Failure>>()?;
        reader.close().map_err(|e|Failure(3,e.to_string()))?;
        let mut groups=if args[3]=="paired" {
            groupPairedReadsPartition(records.into_iter().map(Ok),1000000)?
        } else { records.into_iter().map(|read|vec![read]).collect() };
        let minimum=args[4].parse::<f64>().map_err(|e|Failure(3,e.to_string()))?;
        let margin=args[5].parse::<f64>().map_err(|e|Failure(3,e.to_string()))?;
        let mut hits=Vec::new();
        for group in &mut groups {hits.push(mapGroupedReadsToTax(group,&database,minimum,margin,&mut |m|eprintln!("{m}"))?);}
        let mut sam=File::create(format!("{}.sam",args[6])).map_err(|e|Failure(3,e.to_string()))?;
        sam.write_all(header.getSAMString().as_bytes()).map_err(|e|Failure(3,e.to_string()))?;
        let mut info=File::create(format!("{}.hits.jsonl",args[6])).map_err(|e|Failure(3,e.to_string()))?;
        for (group,hit) in groups.iter().zip(&hits) {
            let ids=hit.taxIDs.iter().map(i32::to_string).collect::<Vec<_>>().join(",");
            writeln!(info,"{{\"taxIDs\":[{ids}],\"numMates\":{}}}",hit.numMates).map_err(|e|Failure(3,e.to_string()))?;
            for read in group {
                let text=read.getSAMString().map_err(|e|Failure(3,e.to_string()))?;
                sam.write_all(text.as_bytes()).map_err(|e|Failure(3,e.to_string()))?;
                if !text.ends_with('\n') {sam.write_all(b"\n").map_err(|e|Failure(3,e.to_string()))?;}
            }
        }
        let mut scores=computeTaxScores(&hits,&database,false,&mut |m|eprintln!("{m}"))?;
        computeNormalizedScores(&mut scores,&database.tree,false)?;
        writeScoresFile(&scores,&database.tree,&format!("{}.scores.tsv",args[6]))
    })();
    if let Err(error)=result {eprintln!("PROBE_FAILURE_STATUS {}",error.0);eprintln!("{error}");std::process::exit(1);}
}
