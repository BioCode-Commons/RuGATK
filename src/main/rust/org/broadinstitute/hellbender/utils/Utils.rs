//! Shared runtime settings from GATK Utils.

use std::sync::{Mutex, OnceLock};

/// Utils.getDuplicatedItems for command-line names. Collectors.toSet()
/// grows a new set as duplicates arrive. Presizing it with the number of
/// repeated arguments would change iteration order in error messages.
#[allow(non_snake_case)]
pub(crate) fn getDuplicatedItems(objects: &[String]) -> Vec<&str> {
    use rupicard_jdk::java::util::hash_set::BorrowedStringSet;
    if objects.len() < 2 {
        return Vec::new();
    }
    let mut unique = BorrowedStringSet::default();
    let mut duplicates = BorrowedStringSet::default();
    for name in objects {
        if !unique.add(name) {
            duplicates.add(name);
        }
    }
    duplicates.iter().collect()
}

/// Report at most one warning, including groups without a platform tag.
#[allow(non_snake_case)]
pub fn warnOnNonIlluminaReadGroups(
    readsHeader: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    logger: &ruhtsjdk::htsjdk::samtools::util::Log,
) {
    use crate::ngs_platform::NGSPlatform;
    if readsHeader.getReadGroups().iter().any(|group| {
        NGSPlatform::fromReadGroupPL(group.getPlatform()) != NGSPlatform::ILLUMINA
    }) {
        logger.warn(["This tool has only been well tested on ILLUMINA-based sequencing data. For other data use at your own risk."]);
    }
}

#[allow(non_snake_case)]
pub(crate) fn validIndex(index: i32, length: i32) -> crate::sample_list::SampleResult<i32> {
    use crate::sample_list::illegal;
    if index < 0 {
        return Err(illegal(format!("the index cannot be negative: {index}")));
    }
    if index >= length {
        return Err(illegal(format!(
            "the index points past the last element of the collection or array: {index} > {}",
            length.wrapping_sub(1)
        )));
    }
    Ok(index)
}

const GATK_RANDOM_SEED: i64 = 47_382_911;
static RANDOM: OnceLock<Mutex<rupicard_jdk::java::util::random::Random>> = OnceLock::new();
static RANDOM_DATA: OnceLock<Mutex<commons_math::random::Well19937c>> = OnceLock::new();

/// Explicitly seeded stream for callers that own their random state.
#[allow(non_snake_case)]
pub fn newRandomGenerator() -> rupicard_jdk::java::util::random::Random {
    rupicard_jdk::java::util::random::Random::new(GATK_RANDOM_SEED)
}

/// Both ordinary QD and AS_QD draw from the same java.util.Random. Preserve
/// the cached second Gaussian across commands in a long-lived process.
pub trait GaussianSource {
    #[allow(non_snake_case)]
    fn nextGaussian(&mut self) -> f64;
}

impl GaussianSource for rupicard_jdk::java::util::random::Random {
    fn nextGaussian(&mut self) -> f64 {
        rupicard_jdk::java::util::random::Random::nextGaussian(self)
    }
}

pub struct SharedRandom;

#[allow(non_snake_case)]
pub fn getRandomGenerator() -> SharedRandom {
    SharedRandom
}

/// Borrow the same invocation stream for one bounded reservoir operation.
/// The lock is released before returning a read or evaluating annotations.
#[allow(non_snake_case)]
pub fn withRandomGenerator<T>(f: impl FnOnce(&mut rupicard_jdk::java::util::random::Random) -> T) -> T {
    f(&mut SharedRandom::stream())
}

impl SharedRandom {
    fn stream() -> std::sync::MutexGuard<'static, rupicard_jdk::java::util::random::Random> {
        // Keep bounded draws and the cached second Gaussian on the same
        // stream. Never hold the lock while processing a caller's item.
        RANDOM
            .get_or_init(|| Mutex::new(newRandomGenerator()))
            .lock()
            .unwrap_or_else(|e| e.into_inner())
    }

    #[allow(non_snake_case)]
    pub fn nextInt(&mut self) -> i32 {
        Self::stream().nextInt()
    }

    #[allow(non_snake_case)]
    pub fn nextDouble(&mut self) -> f64 {
        Self::stream().nextDouble()
    }

    #[allow(non_snake_case)]
    pub fn nextIntBounded(&mut self, bound: i32) -> crate::failure::HtsResult<i32> {
        Self::stream().nextIntBounded(bound)
            .map_err(|e| crate::failure::Failure(3, e.to_string()))
    }
}

impl GaussianSource for SharedRandom {
    fn nextGaussian(&mut self) -> f64 {
        Self::stream().nextGaussian()
    }
}

/// A second generator, independent of the JDK stream used for reservoir sampling.
#[allow(non_snake_case)]
pub(crate) fn newRandomDataGenerator() -> commons_math::random::Well19937c {
    commons_math::random::Well19937c::from_i64(GATK_RANDOM_SEED)
}

/// The shared Commons Math generator used by MathUtils. Handles keep
/// observing the same generator across calls to resetRandomGenerator.
pub struct SharedRandomDataGenerator;

#[allow(non_snake_case)]
pub fn getRandomDataGenerator() -> SharedRandomDataGenerator {
    SharedRandomDataGenerator
}

impl SharedRandomDataGenerator {
    #[allow(non_snake_case)]
    pub fn nextPermutation(&mut self, n: i32, k: i32) -> crate::failure::HtsResult<Vec<i32>> {
        let mut random = RANDOM_DATA
            .get_or_init(|| Mutex::new(newRandomDataGenerator()))
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        crate::math_utils_native::sampleIndicesWithoutReplacement(&mut random, n, k)
    }
}

/// Restore both process-wide streams. Reinitializing the JDK state also
/// discards a cached Gaussian. Caller-owned streams are independent.
#[allow(non_snake_case)]
pub fn resetRandomGenerator() {
    if let Some(random) = RANDOM.get() {
        *random.lock().unwrap_or_else(|e| e.into_inner()) = newRandomGenerator();
    }
    if let Some(random) = RANDOM_DATA.get() {
        *random.lock().unwrap_or_else(|e| e.into_inner()) = newRandomDataGenerator();
    }
}
