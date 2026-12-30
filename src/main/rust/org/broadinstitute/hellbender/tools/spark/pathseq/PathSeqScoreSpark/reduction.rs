//! Hash-partitioned taxon reduction followed by Scala-map/Java-map collection.
use crate::{failure::{Failure,HtsResult},ps_scorer::TaxScores};

pub(super) fn collect(partitions:Vec<TaxScores>,reducers:usize)->HtsResult<TaxScores> {
    if reducers==0 {return Err(Failure(3,"java.lang.ArithmeticException: / by zero".into()));}
    let mut buckets=(0..reducers).map(|_|TaxScores::new()).collect::<Vec<_>>();
    // computeTaxScores emits one value per key per physical map partition.
    // HashPartitioner uses Integer.hashCode and a non-negative remainder.
    for partition in partitions {
        for (&id,value) in partition.entrySet() {
            let bucket=&mut buckets[(i64::from(id).rem_euclid(reducers as i64)) as usize];
            let value=match bucket.get(&id) {Some(previous)=>previous.add(Some(value))?,None=>value.clone()};
            bucket.put(id,value);
        }
    }
    let mut rows=buckets.iter().flat_map(|bucket|bucket.entrySet().map(|(&id,value)|(id,value.clone()))).collect::<Vec<_>>();
    // Spark 3.5 collectAsMap calls Scala 2.13 mutable.HashMap.sizeHint.
    // Integer hashes are unique, so its bucket order is independent of the
    // reducer's internal hash-table iteration. Preserve that order when the
    // original PSScorer constructs new java.util.HashMap<>(collectedMap).
    let requested=(((rows.len()+1) as f64)/0.75) as usize;
    let scala_capacity=requested.max(8).next_power_of_two().max(16);
    rows.sort_by_key(|(id,_)| {
        let hash=(*id as u32)^((*id as u32)>>16);
        ((hash as usize)&(scala_capacity-1),hash as i32)
    });
    let capacity=(rows.len() as f32/0.75+1.0) as i32;
    let mut result=TaxScores::withCapacity(capacity).map_err(|e|Failure(3,e.message()))?;
    for (id,value) in rows {result.put(id,value);}
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ps_pathogen_taxon_score::PSPathogenTaxonScore;
    #[test]
    fn reduction_sums_across_real_partitions_and_preserves_empty_partitions() {
        let score=|n|{let mut s=PSPathogenTaxonScore::new();s.setReferenceLength(100).unwrap();s.addSelfScore(n).unwrap();s};
        let mut a=TaxScores::new();a.put(17,score(0.25));a.put(1,score(1.0));
        let mut b=TaxScores::new();b.put(17,score(0.75));
        let out=collect(vec![a,TaxScores::new(),b],3).unwrap();
        assert_eq!(out.get(&17).unwrap().getSelfScore(),1.0);assert_eq!(out.size(),2);
    }
}
