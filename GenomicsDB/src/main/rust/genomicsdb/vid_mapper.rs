//! VidMapper field projection for local germline queries. Logical slots
//! are kept independent of TileDB attribute order and unused INFO fields.
use super::variant_array_schema::{germline_array_schema, FieldType};
use rugatk_tiledb::array::array_schema::ArraySchema;
use serde_json::Value;
use std::{
    collections::HashMap,
    io::{self, ErrorKind},
    path::Path,
};

#[derive(Debug)]
pub(crate) struct InfoField {
    pub name: std::sync::Arc<str>,
    pub slot: usize,
    pub kind: Combine,
}
#[derive(Clone, Copy, Debug)]
pub(crate) enum Combine {
    Sum,
    ElementWise,
    AlleleSpecific {
        separators: [u8; 2],
        remap_non_ref: bool,
        values: AlleleValues,
    },
}

/// The physical TileDB attributes for a multidimensional VID field are
/// byte vectors. A tuple occupies adjacent logical slots, one per member.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AlleleValues {
    Integer,
    Float,
    Histogram,
}

#[derive(Debug)]
pub(crate) struct QueryFields {
    // Expected name, storage type and shape after VidMapper flattening.
    shapes: HashMap<String, (FieldType, Option<usize>)>,
    slots: Vec<String>,
    pub extra: Vec<InfoField>,
}

fn invalid(message: impl ToString) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message.to_string())
}
fn unsupported(name: &str) -> io::Error {
    io::Error::new(
        ErrorKind::Unsupported,
        format!("Unsupported GenomicsDB VID mapping for {name}"),
    )
}

impl QueryFields {
    pub(super) fn parse(fields: &[Value]) -> io::Result<Self> {
        use FieldType::{Char, Float32, Int32, Int64};
        let mut shapes = HashMap::from([
            ("END".into(), (Int64, Some(1))),
            ("REF".into(), (Char, None)),
            ("ALT".into(), (Char, None)),
            ("QUAL".into(), (Float32, Some(1))),
            ("FILTER".into(), (Int32, None)),
        ]);
        // This describes the internal slots consumed by VariantOperations
        // and the VCF/BCF writers, not physical indices in the input file.
        let canonical = germline_array_schema(Path::new("/array"))?;
        let mut slots = canonical.attributes().to_vec();
        let mut extra = Vec::new();
        for spec in fields {
            let name = spec["name"]
                .as_str()
                .filter(|v| !v.is_empty())
                .ok_or_else(|| invalid("Missing VID field name"))?;
            let class = |c: &str| {
                spec["vcf_field_class"]
                    .as_array()
                    .is_some_and(|v| v.iter().any(|e| e == c))
            };
            if name == "END" || class("FILTER") {
                continue;
            }
            let (is_info, is_format) = (class("INFO"), class("FORMAT"));
            if !is_info && !is_format && name != "ID" {
                return Err(unsupported(name));
            }
            let types = spec["type"]
                .as_array()
                .filter(|t| !t.is_empty())
                .ok_or_else(|| unsupported(name))?;
            let ty = match types[0].as_str() {
                Some("int" | "Integer") => Int32,
                Some("Float" | "float") => Float32,
                Some("String" | "char") => Char,
                _ => return Err(unsupported(name)),
            };
            let dimensions = spec["length"]
                .as_array()
                .filter(|dims| !dims.is_empty())
                .ok_or_else(|| unsupported(name))?;
            let descriptor = |i: usize| {
                dimensions
                    .get(i)
                    .and_then(|dim| dim["variable_length_descriptor"].as_str())
            };
            let length = descriptor(0).ok_or_else(|| unsupported(name))?;
            let operation = spec["VCF_field_combine_operation"].as_str().unwrap_or("");
            let histogram = operation == "histogram_sum";
            if histogram {
                if !is_info
                    || is_format
                    || types.len() != 2
                    || ty != Float32
                    || !matches!(types[1].as_str(), Some("Integer" | "int"))
                    || dimensions.len() != 2
                    || length != "R"
                    || descriptor(1) != Some("var")
                {
                    return Err(unsupported(name));
                }
            } else if types.len() != 1 {
                return Err(unsupported(name));
            }
            let shape = if dimensions.len() == 1 {
                let width = match length {
                    "A" | "R" | "G" | "PP" | "var" => None,
                    _ => Some(
                        length
                            .parse::<usize>()
                            .ok()
                            .filter(|&n| n > 0)
                            .ok_or_else(|| unsupported(name))?,
                    ),
                };
                (ty, width)
            } else {
                (Char, None)
            };
            if is_format {
                let physical = if is_info {
                    format!("{name}_FORMAT")
                } else {
                    name.to_string()
                };
                let expected = match physical.as_str() {
                    "GT" => (Int32, "PP"),
                    "AD" => (Int32, "R"),
                    "PL" => (Int32, "G"),
                    "PGT" | "PID" => (Char, "var"),
                    "SB" => (Int32, "4"),
                    "DP_FORMAT" | "GQ" | "MIN_DP" | "PS" => (Int32, "1"),
                    _ => return Err(unsupported(name)),
                };
                if dimensions.len() != 1 || (ty, length) != expected {
                    return Err(unsupported(name));
                }
                if shapes.insert(physical, shape).is_some() {
                    return Err(invalid(format!("Duplicate FORMAT field {name}")));
                }
            }
            if !is_info && name != "ID" {
                continue;
            }
            if histogram {
                for member in 0..2 {
                    let key = format!("{name}_tuple_element_{member}");
                    if shapes.insert(key, shape).is_some() {
                        return Err(invalid(format!("Duplicate histogram field {name}")));
                    }
                }
            } else if shapes.insert(name.to_owned(), shape).is_some() {
                return Err(invalid(format!("Duplicate INFO field {name}")));
            }
            if canonical.attributes().iter().any(|key| key == name) {
                let expected = match name {
                    "ID" => (Char, "var"),
                    "DP" => (Int32, "1"),
                    "MLEAC" => (Int32, "A"),
                    "MLEAF" => (Float32, "A"),
                    "RAW_MQandDP" => (Int32, "2"),
                    "BaseQRankSum" | "ReadPosRankSum" | "MQRankSum" | "InbreedingCoeff"
                    | "ExcessHet" => (Float32, "1"),
                    _ => return Err(unsupported(name)),
                };
                let allowed = match name {
                    "RAW_MQandDP" => operation == "element_wise_sum",
                    "BaseQRankSum" | "ReadPosRankSum" | "MQRankSum" | "ExcessHet" => {
                        matches!(operation, "" | "median")
                    }
                    _ => operation.is_empty(),
                };
                if !allowed || dimensions.len() != 1 || (ty, length) != expected {
                    return Err(unsupported(name));
                }
                continue;
            }
            // BroadCombinedGVCFOperator excludes annotations without a
            // combine operation. Unknown mappings are never passed through.
            if operation.is_empty()
                && dimensions.len() == 1
                && matches!(
                    name,
                    "AC" | "AF"
                        | "AN"
                        | "FS"
                        | "MQ"
                        | "QD"
                        | "SOR"
                        | "AS_BaseQRankSum"
                        | "AS_FS"
                        | "AS_InbreedingCoeff"
                        | "AS_MQ"
                        | "AS_MQRankSum"
                        | "AS_QD"
                        | "AS_ReadPosRankSum"
                        | "AS_SOR"
                )
            {
                continue;
            }
            if !name
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.'))
            {
                return Err(unsupported(name));
            }
            let kind = match (operation, dimensions.len(), length) {
                ("sum", 1, "1") if ty == Int32 => Combine::Sum,
                ("element_wise_sum", 1, _) if ty == Int32 && shape.1.is_some() => {
                    Combine::ElementWise
                }
                ("element_wise_sum" | "histogram_sum", 2, "R") if descriptor(1) == Some("var") => {
                    let values = match (histogram, ty) {
                        (true, Float32) => AlleleValues::Histogram,
                        (false, Float32) => AlleleValues::Float,
                        (false, Int32) => AlleleValues::Integer,
                        _ => return Err(unsupported(name)),
                    };
                    let separator = |i: usize| {
                        spec["vcf_delimiter"][i]
                            .as_str()
                            .filter(|s| s.len() == 1 && matches!(s.as_bytes()[0], b'|' | b','))
                            .map(|s| s.as_bytes()[0])
                            .ok_or_else(|| unsupported(name))
                    };
                    let separators = [separator(0)?, separator(1)?];
                    if separators[0] == separators[1] {
                        return Err(unsupported(name));
                    }
                    Combine::AlleleSpecific {
                        separators,
                        values,
                        remap_non_ref: !spec["disable_remap_missing_with_non_ref"]
                            .as_bool()
                            .unwrap_or(false),
                    }
                }
                _ => return Err(unsupported(name)),
            };
            extra.push(InfoField {
                name: name.into(),
                slot: slots.len(),
                kind,
            });
            if histogram {
                slots.push(format!("{name}_tuple_element_0"));
                slots.push(format!("{name}_tuple_element_1"));
            } else {
                slots.push(name.to_string());
            }
        }
        Ok(Self {
            shapes,
            slots,
            extra,
        })
    }

    pub(super) fn bind(&self, schema: &ArraySchema) -> io::Result<Vec<Option<usize>>> {
        let mut ids = HashMap::new();
        let mut fields = Vec::with_capacity(schema.attributes().len());
        for (i, key) in schema.attributes().iter().enumerate() {
            let &(ty, width) = self.shapes.get(key).ok_or_else(|| unsupported(key))?;
            fields.push((key.clone(), ty, width));
            ids.insert(key.as_str(), i);
        }
        let expected = ArraySchema::new(
            Path::new("/array"),
            schema.capacity(),
            schema.domain(),
            fields,
        )?;
        if ids.len() != self.shapes.len() || !schema.same_layout(&expected) {
            return Err(invalid("GenomicsDB array fields and vidmap.json disagree"));
        }
        Ok(self
            .slots
            .iter()
            .map(|key| ids.get(key.as_str()).copied())
            .collect())
    }
}

/// Field order for an import is the stable partition of VID declarations:
/// reserved fields, then INFO, then FORMAT. A shared DP has two storage
/// columns. FORMAT values come from FormatFields in its internal order.
pub(crate) struct ImportLayout {
    physical: Vec<(String, FieldType, Option<usize>)>,
    pub info: Vec<ImportField>,
    pub indices: HashMap<Vec<u8>, usize>,
    pub filters: HashMap<Vec<u8>, i32>,
    pub format: Vec<usize>,
    pub allowed_format: u16,
}

pub(crate) struct ImportField {
    pub kind: FieldType,
    pub length: Option<usize>,
    pub alt_count: bool,
    pub matrix: Option<([u8; 2], AlleleValues)>,
    pub missing: Vec<u8>,
}

impl ImportLayout {
    /// The array path belongs to the partition. Its field definitions are
    /// shared by every interval in the same import.
    pub fn schema_for(&self, path: &Path, first: &ArraySchema) -> io::Result<ArraySchema> {
        ArraySchema::new(
            path,
            first.capacity(),
            first.domain(),
            self.physical.clone(),
        )
    }

    pub fn from_vid_map(path: &Path, vid: &str) -> io::Result<(Self, ArraySchema)> {
        use super::variant_array_schema::{build_tiledb_array_schema, Field};
        let mapping: Value = serde_json::from_str(vid).map_err(invalid)?;
        let fields = mapping["fields"]
            .as_array()
            .ok_or_else(|| invalid("Missing GenomicsDB field declarations"))?;
        let projection = QueryFields::parse(fields)?;
        let mut layout = Self {
            physical: Vec::new(),
            info: Vec::new(),
            indices: HashMap::new(),
            filters: HashMap::new(),
            format: Vec::new(),
            allowed_format: 0,
        };
        let mut info = Vec::new();
        let mut format = Vec::new();
        let format_names = [
            "AD", "DP", "GQ", "GT", "MIN_DP", "PGT", "PID", "PL", "PS", "SB",
        ];
        for (id, spec) in fields.iter().enumerate() {
            let name = spec["name"]
                .as_str()
                .ok_or_else(|| invalid("Missing VID name"))?;
            let class = |c: &str| {
                spec["vcf_field_class"]
                    .as_array()
                    .is_some_and(|v| v.iter().any(|n| n == c))
            };
            if spec.get("vcf_name").is_some() {
                return Err(unsupported(name));
            }
            if name == "ID" || name == "END" {
                continue;
            }
            if class("FILTER") {
                if class("FORMAT")
                    || class("INFO")
                    || layout
                        .filters
                        .insert(
                            name.as_bytes().to_owned(),
                            i32::try_from(id).map_err(invalid)?,
                        )
                        .is_some()
                {
                    return Err(unsupported(name));
                }
                continue;
            }
            let matrix = projection.extra.iter().find_map(|f| match f.kind {
                Combine::AlleleSpecific {
                    separators, values, ..
                } if &*f.name == name => Some((separators, values, f.slot)),
                _ => None,
            });
            if let Some((separators, AlleleValues::Histogram, slot)) = matrix {
                // Both tuples are stored as byte vectors. Only their first
                // index is reachable through the logical VCF field name.
                layout
                    .indices
                    .insert(name.as_bytes().to_vec(), layout.info.len());
                for member in 0..2 {
                    info.push(Field {
                        name: &projection.slots[slot + member],
                        data_type: FieldType::Char,
                        length: None,
                    });
                    layout.info.push(ImportField {
                        kind: FieldType::Char,
                        length: None,
                        alt_count: false,
                        matrix: (member == 0).then_some((separators, AlleleValues::Histogram)),
                        missing: Vec::new(),
                    });
                }
                continue;
            }
            let &(kind, length) = projection
                .shapes
                .get(name)
                .ok_or_else(|| unsupported(name))?;
            let field = Field {
                name,
                data_type: kind,
                length,
            };
            if class("FORMAT") {
                let index = format_names
                    .iter()
                    .position(|&n| n == name)
                    .ok_or_else(|| unsupported(name))?;
                layout.format.push(index);
                layout.allowed_format |= 1 << index;
                format.push(field);
            }
            if class("INFO") {
                let missing = match kind {
                    FieldType::Int32 => i32::MAX.to_le_bytes(),
                    FieldType::Float32 => f32::MAX.to_le_bytes(),
                    FieldType::Char if matrix.is_some() => [0; 4],
                    _ => return Err(unsupported(name)),
                };
                if length.is_some_and(|n| n > 1 << 16) {
                    return Err(unsupported(name));
                }
                let alt_count = spec["length"][0]["variable_length_descriptor"] == "A";
                layout
                    .indices
                    .insert(name.as_bytes().to_vec(), layout.info.len());
                layout.info.push(ImportField {
                    kind,
                    length,
                    alt_count,
                    matrix: matrix.map(|(separators, values, _)| (separators, values)),
                    missing: missing.repeat(length.unwrap_or(0)),
                });
                info.push(field);
            }
        }
        // Optional per-sample annotations (for example PID, PGT, PS) may have
        // been removed by ReblockGVCF. Keep the actual FORMAT order.
        if ["AD", "GT", "PL", "ID"]
            .iter()
            .any(|&k| !projection.shapes.contains_key(k))
        {
            return Err(unsupported("germline FORMAT/ID"));
        }
        let schema = build_tiledb_array_schema(path, true, &info, &format)?;
        projection.bind(&schema)?;
        layout.physical = schema
            .attributes()
            .iter()
            .map(|name| {
                let &(ty, width) = projection
                    .shapes
                    .get(name)
                    .ok_or_else(|| unsupported(name))?;
                Ok((name.clone(), ty, width))
            })
            .collect::<io::Result<_>>()?;
        Ok((layout, schema))
    }
}
