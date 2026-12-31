#[cfg(feature = "bwa-index")]
#[path = "integrations/fermilite/build.rs"]
mod fermilite;
#[cfg(feature = "gkl-bgzf")]
#[path = "integrations/gkl-bgzf/build.rs"]
mod gkl_bgzf;

fn main() {
    #[cfg(feature = "bwa-index")]
    fermilite::build();
    emit_tool_usage().expect("embed tool help");
    #[cfg(feature = "gkl-bgzf")]
    gkl_bgzf::build();
}

// Index the release's help pages at compile time. Each page follows its
// tool's package, so neither a JAR nor a run-time resource path is needed.
fn emit_tool_usage() -> std::io::Result<()> {
    use std::{collections::BTreeMap, env, fs, path::{Path, PathBuf}};

    fn collect(dir: &Path, pages: &mut BTreeMap<String, PathBuf>) -> std::io::Result<()> {
        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            let kind = entry.file_type()?;
            if kind.is_dir() {
                collect(&entry.path(), pages)?;
            } else if kind.is_file() {
                let filename = entry.file_name();
                let Some(name) = filename.to_str().and_then(|s| s.strip_suffix(".usage.txt")) else {
                    continue;
                };
                if !name.ends_with(".hidden") {
                    assert!(pages.insert(name.to_owned(), entry.path()).is_none(),
                            "duplicate command help for {name}");
                }
            }
        }
        Ok(())
    }

    let root = Path::new("src/main/resources/org/broadinstitute/hellbender/tools");
    println!("cargo:rerun-if-changed={}", root.display());
    let mut pages = BTreeMap::new();
    collect(root, &mut pages)?;
    let mut source = String::from("match name {\n");
    for (name, path) in pages {
        #[cfg(not(feature = "preview-cloud-tools"))]
        if matches!(name.as_str(), "FuncotatorDataSourceDownloader" | "ParallelCopyGCSDirectoryIntoHDFSSpark") {
            continue;
        }
        let hidden = path.with_file_name(format!("{name}.hidden.usage.txt"));
        if hidden.is_file() {
            source.push_str(&format!("    {name:?} if show_hidden => Some(include_str!(concat!(env!(\"CARGO_MANIFEST_DIR\"), \"/\", {hidden:?}))),\n"));
        }
        source.push_str(&format!("    {name:?} => Some(include_str!(concat!(env!(\"CARGO_MANIFEST_DIR\"), \"/\", {path:?}))),\n"));
    }
    source.push_str("    _ => None,\n}\n");
    let out = PathBuf::from(env::var_os("OUT_DIR").expect("Cargo sets OUT_DIR"));
    fs::write(out.join("tool_usage.rs"), source)
}
