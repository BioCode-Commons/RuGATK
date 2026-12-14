//! Arithmetic in InbreedingCoeff.calculateIC from GATK 4.7.0.0.
#![allow(non_snake_case)]

pub fn calculateIC(ref_count: f64, het_count: f64, hom_count: f64, sample_count: i32) -> f64 {
    let p = (2.0 * ref_count + het_count) / (2.0 * (ref_count + het_count + hom_count));
    let q = 1.0 - p;
    let expected_hets = 2.0 * p * q * f64::from(sample_count);
    1.0 - (het_count / expected_hets)
}
