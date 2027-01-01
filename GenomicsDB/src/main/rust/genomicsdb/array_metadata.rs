//! Local, per-partition GenomicsDB 1.5.5 array metadata. TileDB 86e7245
//! creates fresh directories and empty marker files with owner-only access.
use std::fs::{self, DirBuilder, File, OpenOptions};
use std::io::{self, ErrorKind, Read, Write};
use std::os::unix::fs::{DirBuilderExt, OpenOptionsExt};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

const WORKSPACE: &str = "__tiledb_workspace.tdb";
const SCHEMA: &str = "__array_schema.tdb";
const LOCK: &str = ".__consolidation_lock";
const META_DIR: &str = "genomicsdb_meta_dir";

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidInput, message)
}

fn create_dir(path: &Path) -> io::Result<()> {
    DirBuilder::new().mode(0o700).create(path)
}

fn write_new(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .mode(0o700)
        .open(path)?;
    file.write_all(bytes)?;
    file.sync_all()
}

pub(super) fn uuid_v4() -> io::Result<String> {
    let mut bytes = [0u8; 16];
    File::open("/dev/urandom")?.read_exact(&mut bytes)?;
    bytes[6] = (bytes[6] & 0x0f) | 0x40;
    bytes[8] = (bytes[8] & 0x3f) | 0x80;
    let hex = format!("{:032x}", u128::from_be_bytes(bytes));
    Ok(format!(
        "{}-{}-{}-{}-{}",
        &hex[..8],
        &hex[8..12],
        &hex[12..16],
        &hex[16..20],
        &hex[20..]
    ))
}

/// StorageManager::workspace_create, without replacement or recursive mkdir.
pub fn create_workspace(path: &Path) -> io::Result<()> {
    let parent = path
        .parent()
        .ok_or_else(|| invalid("Missing workspace parent"))?;
    for marker in [
        WORKSPACE,
        "__tiledb_group.tdb",
        SCHEMA,
        "__metadata_schema.tdb",
    ] {
        if parent.join(marker).try_exists()? {
            return Err(invalid("A workspace cannot be nested in a TileDB object"));
        }
    }
    if let Err(error) = create_dir(path) {
        if error.kind() != ErrorKind::AlreadyExists {
            return Err(error);
        }
        let reason = if !path.symlink_metadata()?.is_dir() {
            " already exists and is not a directory"
        } else if path.join(WORKSPACE).try_exists()? {
            " already exists"
        } else {
            ""
        };
        return Err(io::Error::new(
            ErrorKind::AlreadyExists,
            format!(
                "Error creating GenomicsDB workspace: {}{reason}",
                path.display()
            ),
        ));
    }
    write_new(&path.join(WORKSPACE), b"")
}

/// Array::new_fragment_name, using the final name after Fragment::rename_fragment.
/// The storage manager parses only the timestamp following the first separator
/// after "__". The numeric thread token uses Linux's thread ID.
fn new_fragment_name() -> io::Result<String> {
    let millis = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(io::Error::other)?
        .as_millis();
    let thread = fs::read_link("/proc/thread-self")?;
    let tid = thread
        .file_name()
        .and_then(|name| name.to_str())
        .and_then(|name| name.parse::<u64>().ok())
        .ok_or_else(|| invalid("Invalid Linux thread ID"))?;
    Ok(format!("__{}{tid}_{millis}", uuid_v4()?))
}

/// VariantStorageManager::define_array. WriteState::create owns creation of
/// the returned directory and publishes its marker only after finalization.
pub fn define_array(path: &Path, schema: &[u8]) -> io::Result<PathBuf> {
    let workspace = path
        .parent()
        .ok_or_else(|| invalid("Missing array parent"))?;
    if schema.is_empty() || !workspace.join(WORKSPACE).symlink_metadata()?.is_file() {
        return Err(invalid("Expected a workspace and a nonempty array schema"));
    }
    let fragment = path.join(new_fragment_name()?);
    create_dir(path)?;
    write_new(&path.join(SCHEMA), schema)?;
    write_new(&path.join(LOCK), b"")?;
    Ok(fragment)
}

/// Open an array already defined by the first batch of this load. No
/// incremental import is allowed after a callset map has been published.
pub(crate) fn next_fragment(path: &Path, schema: &[u8]) -> io::Result<PathBuf> {
    let workspace = path
        .parent()
        .ok_or_else(|| invalid("Missing array parent"))?;
    if !path.symlink_metadata()?.is_dir()
        || !workspace.join(WORKSPACE).symlink_metadata()?.is_file()
        || workspace.join("callset.json").try_exists()?
        || !path.join(SCHEMA).symlink_metadata()?.is_file()
        || !path.join(META_DIR).symlink_metadata()?.is_dir()
        || fs::read(path.join(SCHEMA))? != schema
    {
        return Err(invalid(
            "Expected a matching, unpublished GenomicsDB partition",
        ));
    }
    Ok(path.join(new_fragment_name()?))
}

/// Write bounds for a single batch of actual callsets numbered from zero.
/// Columns are inclusive, zero-based TileDB coordinates across all contigs.
/// RapidJSON PrettyWriter uses four spaces and no terminating newline.
pub fn finish_array(
    path: &Path,
    min_column: i64,
    max_column: i64,
    row_count: usize,
) -> io::Result<()> {
    finish_batch(path, min_column, max_column, 0, row_count)
}

/// Each successfully loaded batch publishes a cumulative upper row
/// bound. GenomicsDB's lower bound remains zero for a new workspace.
pub(crate) fn finish_batch(
    path: &Path,
    min_column: i64,
    max_column: i64,
    first_row: usize,
    row_count: usize,
) -> io::Result<()> {
    if min_column < 0 || min_column > max_column || max_column == i64::MAX || row_count == 0 {
        return Err(invalid("Invalid GenomicsDB row or column bounds"));
    }
    let end = first_row
        .checked_add(row_count)
        .ok_or_else(|| invalid("GenomicsDB row count overflow"))?;
    let max_row =
        i64::try_from(end).map_err(|_| invalid("GenomicsDB row count exceeds array domain"))? - 1;
    if !path.symlink_metadata()?.is_dir()
        || !path.join(SCHEMA).symlink_metadata()?.is_file()
        || !path.join(LOCK).symlink_metadata()?.is_file()
    {
        return Err(invalid("Expected a newly defined local TileDB array"));
    }
    let dir = path.join(META_DIR);
    let row_file = dir.join(format!("genomicsdb_meta_{}.json", uuid_v4()?));
    let rows =
        format!("{{\n    \"lb_row_idx\": 0,\n    \"max_valid_row_idx_in_array\": {max_row}\n}}");
    let columns =
        format!("{{\n    \"min_column\": {min_column},\n    \"max_column\": {max_column}\n}}");
    if first_row > 0 {
        if !dir.symlink_metadata()?.is_dir()
            || fs::read(dir.join("genomicsdb_column_bounds.json"))? != columns.as_bytes()
        {
            return Err(invalid("GenomicsDB column bounds changed between batches"));
        }
        return write_new(&row_file, rows.as_bytes());
    }
    create_dir(&dir)?;
    write_new(&row_file, rows.as_bytes())?;
    write_new(
        &dir.join("genomicsdb_column_bounds.json"),
        columns.as_bytes(),
    )
}
