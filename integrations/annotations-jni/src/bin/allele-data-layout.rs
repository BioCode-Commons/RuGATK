//! Emit annotation-owned constants or constructor boundary calls for installation.
fn main() {
    if std::env::args().nth(1).as_deref() == Some("--per-allele-depth") {
        use gatk_rs::depth_per_allele_by_sample as ad;
        println!("{}", ad::getKeyNames());
        println!("{}", ad::INITIAL_DEPTH);
        println!("{}", ad::REFERENCE_SLOT);
        for (genotype, called, likelihoods) in [
            (false, true, true),
            (true, false, true),
            (true, true, false),
            (true, true, true),
        ] {
            println!("{}", u8::from(ad::annotate(genotype, called, likelihoods)));
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--qual-by-depth") {
        use gatk_rs::qual_by_depth::{getKeyNames, Guards};
        println!("{}", getKeyNames());
        for guard in [
            Guards::has_quality as fn(bool) -> bool,
            Guards::has_genotypes,
            Guards::read_raw_qual,
            Guards::variant_genotype,
            Guards::no_ad,
            Guards::no_dp,
        ] {
            println!("{} {}", u8::from(guard(false)), u8::from(guard(true)));
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--mapping-quality") {
        use gatk_rs::mapping_quality as mq;
        println!("{}", mq::getVcfKey());
        println!("{}", u8::from(mq::includeRefAllele()));
        for call in mq::getValueForRead() {
            println!("{call:?}");
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--excess-het") {
        use gatk_rs::excess_het as eh;
        println!("{}", eh::annotation_key());
        println!("{}", eh::format_pattern());
        println!("{}", u8::from(eh::ROUND_GENOTYPE_COUNTS));
        for predicate in [
            eh::founders_absent as fn(bool) -> bool,
            eh::founders_empty,
            eh::calculate_for_variant,
        ] {
            println!(
                "{} {}",
                u8::from(predicate(false)),
                u8::from(predicate(true))
            );
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--mapping-quality-zero") {
        println!("{}", gatk_rs::mapping_quality_zero::getKeyNames());
        println!("{}", gatk_rs::mapping_quality_zero::formattedValuePattern());
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--genotype-counts") {
        for (field, getter) in gatk_rs::genotype_counts::ABI_FIELDS {
            println!("{field} {getter}");
        }
        return;
    }
    for action in gatk_rs::allele_specific_annotation_data::new() {
        println!("{action:?}");
    }
}
