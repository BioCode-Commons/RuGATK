//! JVM proxy handler used by the native HTSJDK progress-reporting codec.
use super::class::Class;
use std::{fs, io, path::Path};

pub fn write(output: &Path) -> io::Result<()> {
    let package = "org/biocodecommons/rugatk/bridge";
    let dir = output.join(package);
    fs::create_dir_all(&dir)?;
    let mut handler = Class::new(
        &format!("{package}/NativeIndexCodec"),
        "java/lang/Object",
        &["java/lang/reflect/InvocationHandler"],
    );
    handler.set_final();
    handler.source_file("NativeIndexCodec.java");
    handler.reference_field_constructor(
        "delegate",
        "Ljava/lang/Object;",
        &[(0, 9), (4, 10), (9, 11)],
    );
    handler.native_throws(
        1,
        "invoke",
        "(Ljava/lang/Object;Ljava/lang/reflect/Method;[Ljava/lang/Object;)Ljava/lang/Object;",
        &["java/lang/Throwable"],
    );
    handler.write(&dir, "NativeIndexCodec")
}
