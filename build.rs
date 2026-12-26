#[cfg(feature = "htsjdk-jni")]
#[path = "integrations/jvm-abi/class.rs"]
pub mod class;
#[cfg(feature = "htsjdk-jni")]
#[path = "integrations/jvm-abi/index.rs"]
mod index;
#[cfg(feature = "htsjdk-jni")]
#[path = "integrations/jvm-abi/genomicsdb.rs"]
mod genomicsdb;
#[cfg(feature = "htsjdk-jni")]
#[path = "src/main/rust/org/broadinstitute/hellbender/utils/read/ReadConstants.rs"]
mod read_constants;
#[cfg(feature = "htsjdk-jni")]
#[path = "integrations/jvm-abi/reference.rs"]
mod reference;
#[cfg(feature = "htsjdk-jni")]
use std::{env, path::PathBuf};

#[cfg(feature = "gkl-bgzf")]
#[path = "integrations/gkl-bgzf/build.rs"]
mod gkl_bgzf;

fn main() {
    #[cfg(feature = "gkl-bgzf")]
    gkl_bgzf::build();
    #[cfg(feature = "htsjdk-jni")]
    emit_jni_classes();
}

#[cfg(feature = "htsjdk-jni")]
fn emit_jni_classes() {
    let output = PathBuf::from(env::var_os("OUT_DIR").expect("Cargo sets OUT_DIR"));
    reference::write(&output).expect("emit reference argument JNI signatures");
    index::write(&output).expect("emit index codec JNI signatures");
    genomicsdb::write(&output).expect("emit GenomicsDB import JNI signatures");
    let mut consumer = class::Class::new(
        "org/biocodecommons/rugatk/bridge/NativeOrderedGenotypeConsumer",
        "java/lang/Object",
        &["java/util/function/Consumer"],
    );
    consumer.constructor(0x0001, "()V", "()V", 0, None);
    consumer.native(0x0001, "accept", "(Ljava/lang/Object;)V");
    // A failing checkcast gets its actual module and class loader information from the VM.
    let genotype = consumer
        .class("htsjdk/variant/variantcontext/Genotype")
        .to_be_bytes();
    consumer.bytecode(
        0x0009,
        "cast",
        "(Ljava/lang/Object;)V",
        (1, 1),
        vec![0x2a, 0xc0, genotype[0], genotype[1], 0x57, 0xb1],
        &[],
    );
    // Query the VM's extended-null-message behavior on the exceptional path.
    let object = consumer.class("java/lang/Object");
    let get_class = consumer
        .reference(object, "getClass", "()Ljava/lang/Class;")
        .to_be_bytes();
    consumer.bytecode(
        0x0009,
        "nullReference",
        "()V",
        (1, 0),
        vec![0x01, 0xb6, get_class[0], get_class[1], 0x57, 0xb1],
        &[],
    );
    consumer
        .write(&output, "NativeOrderedGenotypeConsumer")
        .expect("emit the JNI consumer declaration");
    for name in ["PanelLogLikelihood", "ContaminationLikelihood"] {
        let mut objective = class::Class::new(
            &format!("org/biocodecommons/rugatk/bridge/{name}"),
            "java/lang/Object",
            &["org/apache/commons/math3/analysis/UnivariateFunction"],
        );
        objective.constructor(0x0001, "()V", "()V", 0, None);
        objective.native(0x0001, "value", "(D)D");
        if name == "ContaminationLikelihood" {
            // JNI cannot invoke a signature-polymorphic method directly.
            // Forward three primitives to the handle assembled in Rust.
            let owner = objective.class("java/lang/invoke/MethodHandle");
            let invoke = objective.reference(owner, "invokeExact", "(IDI)D").to_be_bytes();
            objective.bytecode(
                0x0009,
                "invoke",
                "(Ljava/lang/invoke/MethodHandle;IDI)D",
                (5, 5),
                vec![
                    0x2a, 0x1b, 0x28, 0x15, 4, // aload_0, iload_1, dload_2, iload 4
                    0xb6, invoke[0], invoke[1], 0xaf, // invokevirtual, dreturn
                ],
                &[],
            );
        }
        objective.write(&output, name).expect("emit JNI objective signature");
    }
    let mut comparator = class::Class::new(
        "org/biocodecommons/rugatk/bridge/PileupSummaryFileComparator",
        "java/lang/Object",
        &["java/util/Comparator", "java/util/function/Predicate"],
    );
    comparator.constructor(0x0001, "()V", "()V", 0, None);
    comparator.native(0x0001, "compare", "(Ljava/lang/Object;Ljava/lang/Object;)I");
    comparator.native(0x0001, "test", "(Ljava/lang/Object;)Z");
    comparator
        .write(&output, "PileupSummaryFileComparator")
        .expect("emit JNI comparator signature");
}
