use gatk_rs::{failure::Failure, ps_scorer::{self, TaxScores}, ps_pathogen_taxon_score::PSPathogenTaxonScore, ps_pathogen_alignment_hit::PSPathogenAlignmentHit};
use ruhtsjdk::htsjdk::samtools::{SamReader, SamReaderFactory, ValidationStringency};
use std::path::Path;

fn main() {
    let args=std::env::args().collect::<Vec<_>>();
    let result=(||->Result<(),Failure> {
        let db=ps_scorer::readTaxonomyDatabase(&args[1])?;
        match args[2].as_str() {
            "scores-empty" => ps_scorer::writeScoresFile(&TaxScores::new(),&db.tree,&args[3]),
            "scores-valid" => {
                let hits=[PSPathogenAlignmentHit::new(vec![10011],1)];
                let mut scores=ps_scorer::computeTaxScores(&hits,&db,false,&mut |m|eprintln!("PROBE_WARNING {m}"))?;
                ps_scorer::computeNormalizedScores(&mut scores,&db.tree,false)?;
                ps_scorer::writeScoresFile(&scores,&db.tree,&args[3])
            },
            "scores-partial" => {
                let mut scores=TaxScores::new();
                for id in [1,17] {let mut score=PSPathogenTaxonScore::new();score.setKingdomTaxonId(1)?;score.addSelfScore(1.0)?;scores.put(id,score);}
                ps_scorer::writeScoresFile(&scores,&db.tree,&args[3])
            },
            "warnings-null" => ps_scorer::writeMissingReferenceAccessions(&args[3],None,&db,&mut |m|eprintln!("PROBE_WARNING {m}")),
            "warnings" => {
                let mut factory=SamReaderFactory::makeDefault();factory.setValidationStringency(ValidationStringency::SILENT);
                let mut reader=factory.openPath(Path::new(&args[4])).map_err(|e|Failure(3,e.to_string()))?;
                let result=ps_scorer::writeMissingReferenceAccessions(&args[3],reader.getFileHeader(),&db,&mut |m|eprintln!("PROBE_WARNING {m}"));
                reader.close().map_err(|e|Failure(3,e.to_string()))?;
                result
            },
            other => Err(Failure(3,format!("Unknown acceptance mode {other}")))
        }
    })();
    if let Err(error)=result {eprintln!("PROBE_FAILURE_STATUS {}",error.0);eprintln!("{error}");std::process::exit(1);}
}
