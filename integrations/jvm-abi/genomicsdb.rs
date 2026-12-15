//! JVM interface declarations only. GenomicsDBImport callbacks execute in Rust.
use super::class::Class;
use std::{io, path::Path};

pub fn write(output: &Path) -> io::Result<()> {
    let new = |name: &str, interfaces: &[&str]| {
        let mut c = Class::new(
            &format!("org/biocodecommons/rugatk/bridge/{name}"),
            "java/lang/Object",
            interfaces,
        );
        c.set_final();
        c.reference_field_constructor("delegate", "Ljava/lang/Object;", &[]);
        c
    };
    let mut cb = new(
        "ImportCallbacks",
        &[
            "org/genomicsdb/model/ImportConfig$Func",
            "java/util/function/Function",
        ],
    );
    cb.private_field("executor", "Ljava/util/concurrent/ExecutorService;");
    cb.private_field("interval", "Lhtsjdk/samtools/util/Interval;");
    cb.private_field("indices", "Ljava/util/Map;");
    cb.private_field("batchCount", "Ljava/util/concurrent/atomic/AtomicInteger;");
    for field in [
        "batchSize",
        "cloudPrefetchBuffer",
        "cloudIndexPrefetchBuffer",
    ] {
        cb.private_field(field, "I");
    }
    cb.native(
        1,
        "apply",
        "(Ljava/lang/Object;Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
    );
    cb.native(1, "apply", "(Ljava/lang/Object;)Ljava/lang/Object;");
    cb.write(output, "ImportCallbacks")?;

    let mut task = new("ReaderInitializer", &["java/util/concurrent/Callable"]);
    task.private_field("paths", "Ljava/util/Map;");
    task.private_field("sample", "Ljava/lang/String;");
    task.native_throws(1, "call", "()Ljava/lang/Object;", &["java/lang/Exception"]);
    task.write(output, "ReaderInitializer")?;
    let mut initialized = new("InitializedQueryWrapper", &["htsjdk/tribble/FeatureReader"]);
    initialized.private_field("interval", "Lhtsjdk/samtools/util/Interval;");
    initialized.private_field("query", "Ljava/util/concurrent/atomic/AtomicReference;");
    initialized.native_throws(1, "close", "()V", &["java/io/IOException"]);
    initialized.native(1, "getSequenceNames", "()Ljava/util/List;");
    initialized.native(1, "getHeader", "()Ljava/lang/Object;");
    initialized.native(
        1,
        "query",
        "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
    );
    initialized.native(1, "iterator", "()Lhtsjdk/tribble/CloseableTribbleIterator;");
    initialized.write(output, "InitializedQueryWrapper")?;

    let mut reader = new("ImportFeatureReader", &["htsjdk/tribble/FeatureReader"]);
    reader.private_field("path", "Ljava/nio/file/Path;");
    reader.native_throws(1, "close", "()V", &["java/io/IOException"]);
    reader.native(1, "getSequenceNames", "()Ljava/util/List;");
    reader.native(1, "getHeader", "()Ljava/lang/Object;");
    reader.native(1, "isQueryable", "()Z");
    for (method, params) in [
        ("query", "Ljava/lang/String;II"),
        ("query", "Lhtsjdk/samtools/util/Locatable;"),
        ("iterator", ""),
    ] {
        reader.native_throws(
            1,
            method,
            &format!("({params})Lhtsjdk/tribble/CloseableTribbleIterator;"),
            &["java/io/IOException"],
        );
    }
    reader.write(output, "ImportFeatureReader")?;

    let mut it = new(
        "NoMnpIterator",
        &["htsjdk/tribble/CloseableTribbleIterator"],
    );
    it.private_field("path", "Ljava/nio/file/Path;");
    it.native(1, "close", "()V");
    it.native(1, "iterator", "()Ljava/util/Iterator;");
    it.native(1, "hasNext", "()Z");
    it.native(1, "next", "()Ljava/lang/Object;");
    it.write(output, "NoMnpIterator")?;

    let mut bad = Class::new(
        "org/broadinstitute/hellbender/exceptions/UserException$BadInput",
        "org/broadinstitute/hellbender/exceptions/UserException",
        &[],
    );
    bad.constructor(1, "(Ljava/lang/String;)V", "(Ljava/lang/String;)V", 1, None);
    bad.write(output, "UserException$BadInput")
}
