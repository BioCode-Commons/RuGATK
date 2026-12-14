use gatk_rs::as_inbreeding_coeff::{self, AlleleCounts};
use gatk_rs::inbreeding_coeff;
use jni::{objects::JClass, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_inbreedingCoefficient(
    _env: JNIEnv, _class: JClass, refs: f64, hets: f64, homs: f64, samples: i32,
) -> f64 {
    inbreeding_coeff::calculateIC(refs, hets, homs, samples)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_inbreedingBiallelic(
    _env: JNIEnv, _class: JClass, ref_ac: f64, alt_ac: f64, hets: f64, samples: i32,
) -> f64 {
    as_inbreeding_coeff::calculateIC(AlleleCounts::Biallelic { ref_ac, alt_ac }, hets, samples)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_inbreedingMultiallelic(
    _env: JNIEnv, _class: JClass, alt_ac: f64, called_chromosomes: i32, hets: f64, samples: i32,
) -> f64 {
    as_inbreeding_coeff::calculateIC(
        AlleleCounts::Multiallelic { alt_ac, called_chromosomes }, hets, samples,
    )
}
