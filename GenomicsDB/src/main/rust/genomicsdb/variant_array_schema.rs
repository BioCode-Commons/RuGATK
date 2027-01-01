//! GenomicsDB 1.5.5 VidMapper::build_tiledb_array_schema and
//! VariantStorageManager::define_array for the local GATK import defaults.
use rugatk_tiledb::array::array_schema::ArraySchema;
pub use rugatk_tiledb::array::array_schema::FieldType;
use std::collections::HashSet;
use std::io;
use std::path::Path;

/// A physical VidMapper field after tuple expansion and type resolution.
/// Multidimensional fields use Char for the encoded bytes. A variable
/// allele, genotype or sample count is represented by an absent length.
#[derive(Clone, Copy, Debug)]
pub struct Field<'a> {
    pub name: &'a str,
    pub data_type: FieldType,
    pub length: Option<usize>,
}

/// Keep the INFO and FORMAT lists in their original VidMapper order.
/// Pass the full local array path used by the importer, including workspace.
/// The resulting schema can be serialized before the array exists.
pub fn build_tiledb_array_schema(
    array_path: &Path,
    import_id: bool,
    info: &[Field<'_>],
    format: &[Field<'_>],
) -> io::Result<ArraySchema> {
    use FieldType::{Char, Float32, Int32, Int64};

    // A larger physical tile amortizes zlib member and index overhead.
    // The schema records the capacity. Readers still use the stored value,
    // including for existing workspaces created with 1,000-cell tiles.
    const CAPACITY: usize = if cfg!(feature = "fast-deflate") {
        16_000
    } else {
        1_000
    };
    const DOMAIN: [i64; 4] = [0, i64::MAX - 1, 0, i64::MAX - 1];
    let mut fields = vec![
        ("END".to_owned(), Int64, Some(1)),
        ("REF".to_owned(), Char, None),
        ("ALT".to_owned(), Char, None),
    ];
    if import_id {
        fields.push(("ID".to_owned(), Char, None));
    }
    fields.push(("QUAL".to_owned(), Float32, Some(1)));
    fields.push(("FILTER".to_owned(), Int32, None));

    let mut info_names = HashSet::new();
    for field in info {
        if field.name != "END" {
            info_names.insert(field.name);
            fields.push((field.name.to_owned(), field.data_type, field.length));
        }
    }
    for field in format {
        if field.name == "END" {
            continue;
        }
        // A shared INFO/FORMAT name is split by VidMapper::flatten_field.
        // An already resolved name such as DP_FORMAT is retained as supplied.
        let name = if info_names.contains(field.name) {
            format!("{}_FORMAT", field.name)
        } else {
            field.name.to_owned()
        };
        fields.push((name, field.data_type, field.length));
    }
    ArraySchema::new(array_path, CAPACITY, DOMAIN, fields)
}

/// Physical fields of the supported germline single-callset import layout.
/// The caller must resolve the header and check this layout before import.
pub fn germline_array_schema(array_path: &Path) -> io::Result<ArraySchema> {
    use FieldType::{Char, Float32, Int32};
    let field = |name, data_type, length| Field {
        name,
        data_type,
        length,
    };
    let int = |name| field(name, Int32, Some(1));
    let float = |name| field(name, Float32, Some(1));
    let info = [
        int("DP"),
        float("BaseQRankSum"),
        float("ExcessHet"),
        float("InbreedingCoeff"),
        field("MLEAC", Int32, None),
        field("MLEAF", Float32, None),
        float("MQRankSum"),
        field("RAW_MQandDP", Int32, Some(2)),
        float("ReadPosRankSum"),
    ];
    let format = [
        field("AD", Int32, None),
        int("DP"),
        int("GQ"),
        field("GT", Int32, None),
        int("MIN_DP"),
        field("PGT", Char, None),
        field("PID", Char, None),
        field("PL", Int32, None),
        int("PS"),
        field("SB", Int32, Some(4)),
    ];
    build_tiledb_array_schema(array_path, true, &info, &format)
}
