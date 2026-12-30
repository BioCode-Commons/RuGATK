use gatk_rs::{failure::Failure, ps_pathogen_alignment_hit::PSPathogenAlignmentHit,
    ps_scorer::{readTaxonomyDatabase,computeTaxScores,computeNormalizedScores,writeScoresFile}};
fn main() {
    let args=std::env::args().collect::<Vec<_>>();
    let result=(||->Result<(),Failure> {
        let db=readTaxonomyDatabase(&args[1])?;
        let input=std::fs::read_to_string(&args[2]).map_err(|e|Failure(3,e.to_string()))?;
        let mut hits=Vec::new();
        for line in input.lines() {
            let mut fields=line.split('\t');
            let n=fields.next().unwrap().parse::<i32>().map_err(|e|Failure(3,e.to_string()))?;
            let ids=fields.next().unwrap_or("").split(',').filter(|s|!s.is_empty())
                .map(|v|v.parse::<i32>().map_err(|e|Failure(3,e.to_string()))).collect::<Result<Vec<_>,Failure>>()?;
            hits.push(PSPathogenAlignmentHit::new(ids,n));
        }
        let mut scores=computeTaxScores(&hits,&db,args[3]=="true",&mut |m|eprintln!("{m}"))?;
        computeNormalizedScores(&mut scores,&db.tree,args[4]=="true")?;
        writeScoresFile(&scores,&db.tree,&args[5])
    })();
    if let Err(error)=result { eprintln!("{error}");std::process::exit(1); }
}
