//! The two frequency calculations in AS_InbreedingCoeff.calculateIC.
#![allow(non_snake_case)]

pub enum AlleleCounts {
    Biallelic {
        ref_ac: f64,
        alt_ac: f64,
    },
    Multiallelic {
        alt_ac: f64,
        called_chromosomes: i32,
    },
}

pub fn calculateIC(counts: AlleleCounts, het_count: f64, sample_count: i32) -> f64 {
    let (ref_af, alt_af) = match counts {
        AlleleCounts::Biallelic { ref_ac, alt_ac } => {
            let ref_af = ref_ac / (alt_ac + ref_ac);
            (ref_af, 1.0 - ref_af)
        }
        AlleleCounts::Multiallelic {
            alt_ac,
            called_chromosomes,
        } => {
            let alt_af = alt_ac / f64::from(called_chromosomes);
            (1.0 - alt_af, alt_af)
        }
    };
    1.0 - (het_count / (2.0 * ref_af * alt_af * f64::from(sample_count)))
}

pub const MIN_SAMPLES: i32 = 10;
