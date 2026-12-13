//! Random access to GATK's canonical genotype-likelihood ordering.
use crate::genotype_allele_counts::GenotypeAlleleCounts;
use std::{collections::BTreeMap, sync::Mutex};

/// Maximum number of genotype entries stored for each ploidy by GATK 4.7.0.0.
pub const MAX_CACHE_SIZE: usize = 5000;

static CACHES: Mutex<BTreeMap<i32, Vec<GenotypeAlleleCounts>>> = Mutex::new(BTreeMap::new());

/// Return an owned genotype so that advancing it cannot alter another caller's result.
pub fn get(ploidy: i32, genotype_index: i32) -> Result<GenotypeAlleleCounts, &'static str> {
    if ploidy < 0 || genotype_index < 0 {
        return Err("ploidy and genotype index must be nonnegative");
    }
    let index = genotype_index as usize;
    let (mut result, steps) = {
        let mut caches = CACHES.lock().map_err(|_| "genotype cache lock poisoned")?;
        let cache = caches.entry(ploidy).or_default();
        if cache.len() <= index && cache.len() < MAX_CACHE_SIZE {
            let new_size = (2 * cache.len() + 1).max(index).min(MAX_CACHE_SIZE);
            if cache.is_empty() {
                cache.push(GenotypeAlleleCounts::first(ploidy as u32));
            }
            while cache.len() < new_size {
                let next = cache[cache.len() - 1].next_genotype();
                cache.push(next);
            }
        }
        let cached_index = index.min(cache.len() - 1);
        (cache[cached_index].clone(), index - cached_index)
    };
    result.increase_by(steps as u32);
    Ok(result)
}
