//! JVM-visible signatures and superclass calls only. GATKPath methods run in Rust.
use super::class::Class;
use std::{io, path::Path};
pub fn write(dir: &Path) -> io::Result<()> {
    use crate::read_constants as reads;
    let mut constants = Class::new(reads::CLASS, "java/lang/Object", &[]);
    constants.set_final();
    constants.source_file("ReadConstants.java");
    constants.constructor(2, "()V", "()V", 0, None);
    constants.static_enum(
        reads::DEFAULT_READ_VALIDATION_STRINGENCY,
        "htsjdk/samtools/ValidationStringency",
        reads::INITIAL_VALIDATION_STRINGENCY,
    );
    constants.constant_int("UNSET_POSITION", reads::UNSET_POSITION);
    constants.constant_int("NO_MAPPING_QUALITY", reads::NO_MAPPING_QUALITY);
    constants.constant_string("UNSET_CONTIG", reads::UNSET_CONTIG);
    constants.constant_string("NULL_SEQUENCE_STRING", reads::NULL_SEQUENCE_STRING);
    constants.write(dir, "ReadConstants")?;
    let path = "org/broadinstitute/hellbender/engine/GATKPath";
    let hts = "htsjdk/io/HtsPath";
    for (short, parent) in [
        ("GATKException", "java/lang/RuntimeException"),
        ("UserException", "java/lang/RuntimeException"),
        (
            "UserException$CouldNotReadInputFile",
            "org/broadinstitute/hellbender/exceptions/UserException",
        ),
        (
            "UserException$CouldNotCreateOutputFile",
            "org/broadinstitute/hellbender/exceptions/UserException",
        ),
    ] {
        let mut c = Class::new(
            &format!("org/broadinstitute/hellbender/exceptions/{short}"),
            parent,
            &[],
        );
        c.source_file(&format!("{}.java", short.split('$').next().unwrap()));
        c.serial_version(0);
        for (sig, args) in [
            ("(Ljava/lang/String;)V", 1),
            ("(Ljava/lang/String;Ljava/lang/Throwable;)V", 2),
        ] {
            c.constructor(1, sig, sig, args, None);
        }
        c.write(dir, short)?;
    }
    let mut c = Class::new(
        path,
        hts,
        &[
            "org/broadinstitute/barclay/argparser/TaggedArgument",
            "java/io/Serializable",
        ],
    );
    c.source_file("GATKPath.java");
    c.serial_version(1);
    c.constant_string("HDFS_SCHEME", "hdfs");
    c.private_field("tagName", "Ljava/lang/String;");
    let map = "Ljava/util/Map<Ljava/lang/String;Ljava/lang/String;>;";
    c.generic_field("tagAttributes", "Ljava/util/Map;", map);
    let bridge_name = "org/biocodecommons/rugatk/bridge/GATKPathMethods";
    let mut bridge = Class::new(bridge_name, "java/lang/Object", &[]);
    let read_path = "Lorg/broadinstitute/hellbender/engine/GATKPath;";
    // Each scalar option gets a distinct, unshared carrier instance. The
    // declared type lets Barclay construct GATKPath and populate its tags.
    bridge.private_field("argument", read_path);
    let copy = format!("({read_path})V");
    let copy_target = format!("({read_path}{read_path})V");
    c.constructor(1, "(Ljava/lang/String;)V", "(Ljava/lang/String;)V", 1, None);
    bridge.native(9, "copyTags", &copy_target);
    c.constructor(
        1,
        &copy,
        "(Lhtsjdk/io/HtsPath;)V",
        1,
        Some((bridge_name, "copyTags", &copy_target)),
    );
    for (name, sig, slots, ret) in [
        ("toPath", "()Ljava/nio/file/Path;", 1, 0xb0),
        ("toString", "()Ljava/lang/String;", 1, 0xb0),
        ("equals", "(Ljava/lang/Object;)Z", 2, 0xac),
        ("hashCode", "()I", 1, 0xac),
        ("getInputStream", "()Ljava/io/InputStream;", 1, 0xb0),
        ("getOutputStream", "()Ljava/io/OutputStream;", 1, 0xb0),
        ("getTag", "()Ljava/lang/String;", 1, 0xb0),
        ("setTag", "(Ljava/lang/String;)V", 2, 0xb1),
        ("getTagAttributes", "()Ljava/util/Map;", 1, 0xb0),
        ("setTagAttributes", "(Ljava/util/Map;)V", 2, 0xb1),
        ("isHadoopURL", "()Z", 1, 0xac),
    ] {
        let target = format!("({read_path}{}", &sig[1..]);
        let generic = match name {
            "getTagAttributes" => Some(format!("(){map}")),
            "setTagAttributes" => Some(format!("({map})V")),
            _ => None,
        };
        c.callback(
            1,
            (name, sig),
            (bridge_name, &target),
            slots,
            ret,
            generic.as_deref(),
        );
        bridge.native(9, name, &target);
    }
    let tag_comparison="(Lorg/broadinstitute/barclay/argparser/TaggedArgument;Lorg/broadinstitute/barclay/argparser/TaggedArgument;)Z";
    c.callback(
        8,
        ("tagNameAndAttributesAreEqual", tag_comparison),
        (bridge_name, tag_comparison),
        2,
        0xac,
        None,
    );
    bridge.native(9, "tagNameAndAttributesAreEqual", tag_comparison);
    bridge.write(dir, "GATKPathMethods")?;
    c.write(dir, "GATKPath")
}
