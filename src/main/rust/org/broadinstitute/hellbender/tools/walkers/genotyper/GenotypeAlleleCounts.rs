//! A sparse unphased genotype and its index in VCF genotype-likelihood order.
//! Mirrors tools/walkers/genotyper/GenotypeAlleleCounts.java from GATK 4.7.0.0.

use crate::{
    genotype_index_calculator::genotype_count, index_range::IndexRange,
    int_bi_consumer::IntBiConsumer, int_to_double_bi_function::IntToDoubleBiFunction,
};
use std::{
    cmp::Ordering,
    fmt,
    hash::{Hash, Hasher},
};

#[derive(Debug, Clone)]
pub struct GenotypeAlleleCounts {
    ploidy: u32,
    index: u32,
    // Java retains unused pairs after increase(). Its equals() compares that
    // entire array. Keep its logical length separately to preserve this behavior.
    pairs: Vec<(u32, u32)>,
    distinct: usize,
}

impl GenotypeAlleleCounts {
    pub fn first(ploidy: u32) -> Self {
        let pairs = if ploidy == 0 {
            vec![]
        } else {
            vec![(0, ploidy)]
        };
        Self {
            ploidy,
            index: 0,
            distinct: pairs.len(),
            pairs,
        }
    }

    pub fn ploidy(&self) -> u32 {
        self.ploidy
    }
    pub fn index(&self) -> u32 {
        self.index
    }
    pub fn distinct_allele_count(&self) -> usize {
        self.distinct
    }
    pub fn allele_counts(&self) -> &[(u32, u32)] {
        &self.pairs[..self.distinct]
    }

    pub fn increase(&mut self) {
        if self.distinct == 0 {
            return;
        }
        let (allele, copies) = self.pairs[0];
        let next = allele + 1;
        let consecutive = self.distinct > 1 && self.pairs[1].0 == next;

        if copies == 1 && consecutive {
            self.pairs.copy_within(1..self.distinct, 0);
            self.distinct -= 1;
            self.pairs[0].1 += 1;
        } else if copies == 1 {
            self.pairs[0] = (next, 1);
        } else {
            self.pairs[0] = (0, copies - 1);
            if consecutive {
                self.pairs[1].1 += 1;
            } else {
                if self.pairs.len() == self.distinct {
                    self.pairs.push((0, 0));
                }
                self.pairs.copy_within(1..self.distinct, 2);
                self.pairs[1] = (next, 1);
                self.distinct += 1;
            }
        }
        self.index += 1;
    }

    pub fn increase_by(&mut self, steps: u32) {
        for _ in 0..steps {
            self.increase();
        }
    }

    pub fn next_genotype(&self) -> Self {
        let mut next = self.clone();
        next.increase();
        let preserves_array =
            self.distinct > 1 && self.pairs[0].1 > 1 && self.pairs[1].0 == self.pairs[0].0 + 1;
        if !preserves_array {
            next.pairs.truncate(next.distinct);
        }
        next
    }

    pub fn iterable(
        ploidy: u32,
        allele_count: u32,
    ) -> Result<impl ExactSizeIterator<Item = Self>, String> {
        let limit = genotype_count(ploidy, allele_count)?;
        let mut current = Self::first(ploidy);
        Ok((0..limit).map(move |index| {
            if index != 0 {
                current.increase();
            }
            current.clone()
        }))
    }

    pub fn allele_index_at(&self, rank: usize) -> Option<u32> {
        self.allele_counts().get(rank).map(|pair| pair.0)
    }

    pub fn allele_count_at(&self, rank: usize) -> Option<u32> {
        self.allele_counts().get(rank).map(|pair| pair.1)
    }

    pub fn allele_rank_for(&self, allele: u32) -> i64 {
        match self
            .allele_counts()
            .binary_search_by_key(&allele, |pair| pair.0)
        {
            Ok(rank) => rank as i64,
            Err(insert_at) => -(insert_at as i64) - 1,
        }
    }

    pub fn contains_allele(&self, allele: u32) -> bool {
        self.allele_rank_for(allele) >= 0
    }

    pub fn allele_count_for(&self, allele: u32) -> u32 {
        self.allele_counts()
            .binary_search_by_key(&allele, |pair| pair.0)
            .map(|rank| self.pairs[rank].1)
            .unwrap_or(0)
    }

    pub fn minimum_allele_index(&self) -> Option<u32> {
        self.allele_counts().first().map(|p| p.0)
    }
    pub fn maximum_allele_index(&self) -> Option<u32> {
        self.allele_counts().last().map(|p| p.0)
    }

    pub fn as_allele_list<'a, T>(&self, alleles: &'a [T]) -> Result<Vec<&'a T>, &'static str> {
        let mut output = Vec::with_capacity(self.ploidy as usize);
        for &(index, copies) in self.allele_counts() {
            let allele = alleles
                .get(index as usize)
                .ok_or("allele index outside allele list")?;
            output.extend(std::iter::repeat_n(allele, copies as usize));
        }
        Ok(output)
    }

    fn ranks(&self) -> IndexRange {
        let distinct =
            i32::try_from(self.distinct).expect("distinct allele count fits a Java index");
        IndexRange::new(0, distinct).expect("nonnegative distinct allele count")
    }

    pub fn for_each_allele_index_and_count(&self, action: impl FnMut(u32, u32)) {
        self.forEachAlleleIndexAndCount(action)
    }

    #[allow(non_snake_case)]
    #[inline]
    pub fn forEachAlleleIndexAndCount(&self, mut action: impl IntBiConsumer<u32>) {
        // The live prefix is exactly the rank range [0, distinctAlleleCount).
        for &(allele, count) in self.allele_counts() {
            action.accept(allele, count);
        }
    }

    pub fn for_each_absent_allele_index(
        &self,
        allele_count: u32,
        mut action: impl FnMut(u32),
    ) -> Result<(), &'static str> {
        if self.distinct == 0 {
            return Err("no present allele for absent-allele traversal");
        }
        let mut present = self.allele_counts().iter().peekable();
        for index in 0..allele_count {
            if present.peek().is_some_and(|pair| pair.0 == index) {
                present.next();
            } else {
                action(index);
            }
        }
        Ok(())
    }

    pub fn sum_over_allele_indices_and_counts(&self, f: impl FnMut(u32, u32) -> f64) -> f64 {
        self.sumOverAlleleIndicesAndCounts(f)
    }

    #[allow(non_snake_case)]
    pub fn sumOverAlleleIndicesAndCounts(&self, mut func: impl IntToDoubleBiFunction<u32>) -> f64 {
        self.ranks()
            .sum(Some(&mut |i| {
                let (allele, count) = self.pairs[i as usize];
                Ok(func.apply(allele, count))
            }))
            .expect("the supplied function is present and infallible")
    }

    pub fn log10_combination_count(&self) -> Result<f64, String> {
        self.log10CombinationCount()
    }

    #[allow(non_snake_case)] // Same method name as the upstream Java class.
    pub fn log10CombinationCount(&self) -> Result<f64, String> {
        #[cfg(feature = "native-genotypes")]
        if self.ploidy <= i32::MAX as u32 {
            return Ok(self.native_log10_combination_count(std::f64::consts::LOG10_E));
        }
        // The worker-only build also retains the original Java int range check.
        let ploidy_log = crate::genotype_math::factorial_log(self.ploidy)?;
        let allele_sum = self.ranks().sum(Some(&mut |i| {
            crate::genotype_math::factorial_log(self.pairs[i as usize].1)
        }))?;
        Ok((ploidy_log - allele_sum) * crate::genotype_math::log10_e()?)
    }

    /// Each copy count is bounded by the ploidy. Sum over the distinct ranks
    /// in the same order as the upstream IndexRange, then convert to log10.
    #[cfg(feature = "native-genotypes")]
    fn native_log10_combination_count(&self, log10_e: f64) -> f64 {
        use commons_math::combinatorics::factorial_log;
        let ploidy_log = factorial_log(self.ploidy);
        let sum = self.sum_over_allele_indices_and_counts(|_, copies| factorial_log(copies));
        (ploidy_log - sum) * log10_e
    }

    /// Keep the exact Java exception for a negative ploidy represented by
    /// the signed-to-unsigned JNI conversion.
    #[allow(non_snake_case)]
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn log10CombinationCountInProcess(
        &self,
        env: &mut jni::JNIEnv,
        log10_e: f64,
    ) -> jni::errors::Result<f64> {
        if self.ploidy <= i32::MAX as u32 {
            return Ok(self.native_log10_combination_count(log10_e));
        }
        fn factorial(env: &mut jni::JNIEnv, n: u32) -> jni::errors::Result<f64> {
            env.call_static_method(
                "org/apache/commons/math3/util/CombinatoricsUtils",
                "factorialLog",
                "(I)D",
                &[(n as i32).into()],
            )?
            .d()
        }
        let ploidy_log = factorial(env, self.ploidy)?;
        let sum = self.ranks().try_sum(|i| factorial(env, self.pairs[i as usize].1))?;
        Ok(crate::math_utils::logToLog10(ploidy_log - sum, log10_e))
    }
    pub fn compare_to(&self, other: &Self) -> Ordering {
        (self.ploidy, self.index).cmp(&(other.ploidy, other.index))
    }

    pub fn java_hash_code(&self) -> i32 {
        (31i32.wrapping_add(self.ploidy as i32))
            .wrapping_mul(31)
            .wrapping_add(self.index as i32)
    }

    pub fn to_unphased_genotype_string(&self) -> String {
        self.to_string()
    }
}

impl PartialEq for GenotypeAlleleCounts {
    fn eq(&self, other: &Self) -> bool {
        self.ploidy == other.ploidy && self.pairs == other.pairs
    }
}
impl Eq for GenotypeAlleleCounts {}
impl Hash for GenotypeAlleleCounts {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.java_hash_code().hash(state);
    }
}
impl fmt::Display for GenotypeAlleleCounts {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut first = true;
        for &(allele, copies) in self.allele_counts() {
            for _ in 0..copies {
                if !first {
                    f.write_str("/")?;
                }
                write!(f, "{allele}")?;
                first = false;
            }
        }
        Ok(())
    }
}
