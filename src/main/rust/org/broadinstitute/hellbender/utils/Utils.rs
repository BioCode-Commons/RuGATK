//! Shared argument checks and runtime settings from GATK Utils.

use crate::failure::{Failure, HtsResult};
use std::fmt::Display;
use std::sync::{Mutex, OnceLock};

fn illegal_argument(message: impl Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

#[allow(non_snake_case)]
pub fn nonNull<T>(object: Option<T>) -> HtsResult<T> {
    nonNullWithMessage(object, "Null object is not allowed here.")
}

/// Utils.nonNull(T, String). Format diagnostics only on the error path.
#[allow(non_snake_case)]
pub fn nonNullWithMessage<T>(object: Option<T>, message: impl Display) -> HtsResult<T> {
    object.ok_or_else(|| illegal_argument(message))
}

/// Utils.nonNull(T, Supplier<String>). The supplier must not run on success.
#[allow(non_snake_case)]
pub fn nonNullWithSupplier<T, S: Display>(
    object: Option<T>,
    message: impl FnOnce() -> S,
) -> HtsResult<T> {
    object.ok_or_else(|| illegal_argument(message()))
}

#[allow(non_snake_case)]
pub fn nonEmpty<T>(collection: Option<&[T]>) -> HtsResult<&[T]> {
    nonEmptyWithMessage(collection, "collection must not be null or empty.")
}

/// Utils.nonEmpty(Collection, String). Return a view of the original collection.
#[allow(non_snake_case)]
pub fn nonEmptyWithMessage<'a, T>(
    collection: Option<&'a [T]>,
    message: &str,
) -> HtsResult<&'a [T]> {
    let values = nonNullWithMessage(collection, format_args!("The collection is null: {message}"))?;
    if values.is_empty() {
        return Err(illegal_argument(format_args!("The collection is empty: {message}")));
    }
    Ok(values)
}

#[allow(non_snake_case)]
pub fn isNonEmpty<T>(collection: Option<&[T]>) -> bool {
    collection.is_some_and(|values| !values.is_empty())
}

/// Utils.nonEmpty(String). An empty string and a null reference have distinct diagnostics.
#[allow(non_snake_case)]
pub fn nonEmptyString(string: Option<&str>) -> HtsResult<&str> {
    nonEmptyStringWithMessage(string, "string must not be null or empty")
}

#[allow(non_snake_case)]
pub fn nonEmptyStringWithMessage<'a>(string: Option<&'a str>, message: &str) -> HtsResult<&'a str> {
    let value = nonNullWithMessage(string, format_args!("The string is null: {message}"))?;
    if value.is_empty() {
        return Err(illegal_argument(format_args!("The string is empty: {message}")));
    }
    Ok(value)
}

#[allow(non_snake_case)]
pub fn containsNoNull<T>(collection: Option<&[Option<T>]>, message: &str) -> HtsResult<()> {
    let values = nonNullWithMessage(collection, message)?;
    if values.iter().any(Option::is_none) {
        return Err(illegal_argument(message));
    }
    Ok(())
}

#[allow(non_snake_case)]
pub fn validateArg(condition: bool, message: impl Display) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(illegal_argument(message))
    }
}

#[allow(non_snake_case)]
pub fn validateArgWithSupplier<S: Display>(
    condition: bool,
    message: impl FnOnce() -> S,
) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(illegal_argument(message()))
    }
}

pub fn validate(condition: bool, message: impl Display) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(Failure(3, format!("java.lang.IllegalStateException: {message}")))
    }
}

#[allow(non_snake_case)]
pub fn validateWithSupplier<S: Display>(
    condition: bool,
    message: impl FnOnce() -> S,
) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(Failure(3, format!("java.lang.IllegalStateException: {}", message())))
    }
}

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

/// Utils.validIndex(int, int, String) uses the supplied diagnostic at either bound.
#[allow(non_snake_case)]
pub fn validIndexWithMessage(
    index: i32,
    length: i32,
    error_message: &str,
) -> crate::sample_list::SampleResult<i32> {
    if index < 0 || index >= length {
        Err(crate::sample_list::illegal(error_message))
    } else {
        Ok(index)
    }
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
