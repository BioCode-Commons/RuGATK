//! Contract of one BQSR column. The read adapter supplies the SAM header and
//! the add callback writes the current column in PerReadCovariateMatrix.
#![allow(non_snake_case)]

use crate::standard_covariate_list::StandardRead;

/// Standard GATK covariates use heterogeneous keys. Each implementation keeps
/// its typed input and error channel, avoiding boxing in the per-base loop.
pub trait Covariate<T = String> {
    const CLASS_NAME: &'static str;
    type Value: ?Sized;
    type Key;
    type Formatted<'a>
    where
        Self: 'a;

    fn recordValues<R: StandardRead<T>>(
        &self,
        read: &mut R,
        recordIndelValues: bool,
        add: impl FnMut(i32, i32, i32, i32) -> Result<(), R::Error>,
    ) -> Result<(), R::Error>;

    fn formatKey(&self, key: i32) -> Self::Formatted<'_>;
    fn keyFromValue(&self, value: &Self::Value) -> Self::Key;
    fn maximumKeyValue(&self) -> i32;

    fn parseNameForReport() -> &'static str {
        Self::CLASS_NAME
            .split_once("Covariate")
            .map_or(Self::CLASS_NAME, |(s, _)| s)
    }
}
