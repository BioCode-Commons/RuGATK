//! Export an existing local workspace without reading the original gVCFs.
//! Keep the exact array layout and row batches. The legacy writer recreates
//! every compressed stream, tile offset, bounding box and fragment marker.
use super::{invalid, read_metadata, ArraySchema, VariantStorageManager};
use crate::genomicsdb::query_metadata::{
    check_row_range, export_sample_count, get_array_column_bounds, read_vid_contigs,
};
use std::collections::BTreeMap;
use std::fs::{self, DirBuilder, OpenOptions};
use std::io::{self, ErrorKind, Write};
use std::os::unix::fs::{DirBuilderExt, MetadataExt, OpenOptionsExt};
use std::path::{Path, PathBuf};

const WORKSPACE: &str = "__tiledb_workspace.tdb";
const SCHEMA: &str = "__array_schema.tdb";
const META: &str = "genomicsdb_meta_dir";
const LOCK: &str = ".__consolidation_lock";
const COLUMNS: &str = "genomicsdb_column_bounds.json";
const MAX_METADATA: usize = 256 << 20;
const MAX_TILE: usize = 64 << 20;

fn directory(path: &Path) -> io::Result<PathBuf> {
    let path = if path.as_os_str().is_empty() { Path::new(".") } else { path };
    let mut prefix = PathBuf::new();
    for part in std::path::absolute(path)?.components() {
        prefix.push(part.as_os_str());
        if !prefix.symlink_metadata()?.is_dir() {
            return Err(invalid("Expected a local directory without symbolic links"));
        }
    }
    prefix.canonicalize()
}

// Refuse links and non-regular files, even among entries not copied. Compare
// identity and change times again before publishing the new workspace.
type Snapshot = BTreeMap<PathBuf, (u64, u64, u64, i64, i64)>;

fn inspect(path: &Path, depth: u8, snapshot: &mut Snapshot) -> io::Result<()> {
    let st = path.symlink_metadata()?;
    if st.is_dir() {
        if depth > 2 {
            return Err(invalid("Unexpected nested GenomicsDB directory"));
        }
        for entry in fs::read_dir(path)? {
            inspect(&entry?.path(), depth + 1, snapshot)?;
        }
    } else if !st.is_file() || st.nlink() != 1 {
        return Err(invalid("Workspace contains a link or special file"));
    }
    snapshot.insert(path.to_owned(), (st.dev(), st.ino(), st.len(), st.ctime(), st.ctime_nsec()));
    Ok(())
}

fn write_file(path: &Path, data: &[u8]) -> io::Result<()> {
    let mut file = OpenOptions::new().write(true).create_new(true).mode(0o600).open(path)?;
    file.write_all(data)?;
    file.sync_all()
}

fn copy_metadata(src: &Path, dest: &Path, name: &str) -> io::Result<()> {
    let body = read_metadata(&src.join(name), MAX_METADATA)?;
    if body.is_empty() {
        return Err(invalid("Empty GenomicsDB metadata file"));
    }
    write_file(&dest.join(name), &body)
}

fn require_empty(path: &Path) -> io::Result<()> {
    let st = path.symlink_metadata()?;
    if !st.is_file() || st.len() != 0 {
        return Err(invalid("Expected an empty GenomicsDB marker"));
    }
    Ok(())
}

fn rewrite_partition(
    storage: &VariantStorageManager,
    name: &str,
    samples: usize,
    staged: &Path,
    destination: &Path,
) -> io::Result<()> {
    let src = storage.workspace.join(name);
    let dest = staged.join(name);
    let target = destination.join(name);
    require_empty(&src.join(LOCK))?;
    let (low, high) = get_array_column_bounds(&src)?;
    if low > high {
        return Err(invalid("Invalid GenomicsDB partition bounds"));
    }
    let ends = check_row_range(&src, samples)?;
    let mut empty_schema = None;
    let fragments = storage.open_partition(name, &ends, |schema| {
        empty_schema = Some(schema.at_path(&target)?);
        Ok(())
    })?;
    let schema: ArraySchema = match fragments.first() {
        Some(array) => array.get_array_schema().at_path(&target)?,
        None => empty_schema.ok_or_else(|| invalid("Missing empty partition schema"))?,
    };
    DirBuilder::new().mode(0o700).create(&dest)?;
    write_file(&dest.join(SCHEMA), &schema.serialize())?;
    write_file(&dest.join(LOCK), &[])?;
    for fragment in fragments {
        let id = fragment.fragment.file_name().ok_or_else(|| invalid("Missing fragment name"))?;
        require_empty(&fragment.fragment.join("__tiledb_fragment.tdb"))?;
        fragment.rebuild(&dest.join(id), true)?;
    }
    let metadata = src.join(META);
    let out = dest.join(META);
    DirBuilder::new().mode(0o700).create(&out)?;
    copy_metadata(&metadata, &out, COLUMNS)?;
    for entry in fs::read_dir(&metadata)? {
        let file = entry?.file_name();
        let Some(base) = file.to_str() else { continue };
        if base.starts_with("genomicsdb_meta_") && base.ends_with(".json") {
            let data = read_metadata(&metadata.join(base), MAX_METADATA)?;
            let row: serde_json::Value = serde_json::from_slice(&data).map_err(io::Error::other)?;
            if row.get("lb_row_idx").is_some() && row.get("max_valid_row_idx_in_array").is_some() {
                write_file(&out.join(base), &data)?;
            }
        }
    }
    if check_row_range(&dest, samples)? != ends {
        return Err(invalid("Exported GenomicsDB row ranges changed"));
    }
    Ok(())
}

fn build(storage: &VariantStorageManager, staged: &Path, destination: &Path) -> io::Result<()> {
    let source = &storage.workspace;
    for name in ["callset.json", "vidmap.json", "vcfheader.vcf"] {
        copy_metadata(source, staged, name)?;
    }
    let samples = export_sample_count(staged)?;
    read_vid_contigs(&staged.join("vidmap.json"))?;
    let mut found = false;
    for entry in fs::read_dir(source)? {
        let entry = entry?;
        if entry.file_type()?.is_dir() {
            let id = entry.file_name();
            let name = id.to_str().ok_or_else(|| invalid("Invalid GenomicsDB partition name"))?;
            rewrite_partition(storage, name, samples, staged, destination)?;
            found = true;
        }
    }
    if !found {
        return Err(invalid("No complete GenomicsDB partitions"));
    }
    Ok(())
}

#[cfg(target_os = "linux")]
fn publish(src: &Path, dest: &Path) -> io::Result<()> {
    use std::ffi::{c_char, c_int, c_uint, CString};
    use std::os::unix::ffi::OsStrExt;
    const AT_FDCWD: c_int = -100;
    const RENAME_NOREPLACE: c_uint = 1;
    unsafe extern "C" {
        fn renameat2(olddirfd: c_int, oldpath: *const c_char, newdirfd: c_int,
                     newpath: *const c_char, flags: c_uint) -> c_int;
    }
    let path = |p: &Path| CString::new(p.as_os_str().as_bytes()).map_err(io::Error::other);
    let src = path(src)?;
    let dest = path(dest)?;
    // SAFETY: Both paths are absolute, NUL-terminated and live until the call
    // returns. The kernel refuses replacement atomically, including an empty
    // directory or a symlink created after our initial existence check.
    let rc = unsafe {
        renameat2(AT_FDCWD, src.as_ptr(), AT_FDCWD, dest.as_ptr(), RENAME_NOREPLACE)
    };
    if rc == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

#[cfg(not(target_os = "linux"))]
fn publish(_: &Path, _: &Path) -> io::Result<()> {
    Err(io::Error::new(ErrorKind::Unsupported, "Atomic workspace export requires Linux"))
}

/// Publish a complete new local workspace. Never merge, update, or replace
/// an existing path. A failed export cannot expose a workspace at destination.
pub fn export_compatible_workspace(source: &Path, destination: &Path) -> io::Result<()> {
    if source.as_os_str().is_empty() {
        return Err(invalid("Missing workspace source"));
    }
    let source = directory(source)?;
    let name = destination.file_name().ok_or_else(|| invalid("Missing workspace destination"))?;
    let parent = destination.parent().ok_or_else(|| invalid("Missing destination parent"))?;
    let parent = directory(parent)?;
    if parent.starts_with(&source) {
        return Err(invalid("Cannot export into the source workspace"));
    }
    for marker in [WORKSPACE, "__tiledb_group.tdb", SCHEMA, "__metadata_schema.tdb"] {
        if parent.join(marker).try_exists()? {
            return Err(invalid("Cannot export inside another TileDB object"));
        }
    }
    let destination = parent.join(name);
    match destination.symlink_metadata() {
        Err(error) if error.kind() == ErrorKind::NotFound => (),
        Err(error) => return Err(error),
        Ok(_) => {
            return Err(io::Error::new(
                ErrorKind::AlreadyExists,
                "Workspace destination already exists",
            ));
        }
    }
    let mut before = Snapshot::new();
    inspect(&source, 0, &mut before)?;
    require_empty(&source.join(WORKSPACE))?;
    let storage = VariantStorageManager::new(&source, MAX_METADATA, MAX_TILE)?;
    let id = crate::genomicsdb::array_metadata::uuid_v4()?;
    let temp = parent.join(format!(".rugatk-export-{id}"));
    DirBuilder::new().mode(0o700).create(&temp)?;
    let result = (|| {
        build(&storage, &temp, &destination)?;
        let mut after = Snapshot::new();
        inspect(&source, 0, &mut after)?;
        if before != after {
            return Err(invalid("Source workspace changed during export"));
        }
        write_file(&temp.join(WORKSPACE), &[])?;
        publish(&temp, &destination)
    })();
    if result.is_err() {
        let _ = fs::remove_file(temp.join(WORKSPACE));
        let _ = fs::remove_dir_all(&temp);
    }
    result
}
