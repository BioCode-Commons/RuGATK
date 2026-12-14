//! Emit the Rust constructor's JDK boundary calls for installation.
fn main() {
    for action in gatk_rs::allele_specific_annotation_data::new() {
        println!("{action:?}");
    }
}
