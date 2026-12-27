//! The two adapter sequences retain the orientation used by GATK.
#![allow(non_snake_case)]
pub trait AdapterPair {
    fn get3PrimeAdapter(&self) -> &str;
    fn get5PrimeAdapter(&self) -> &str;
    fn getName(&self) -> &str;
}
