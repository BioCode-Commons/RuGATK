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

// Retain the VCF cardinality as well as the physical array width. A, R
// and G all have variable storage, but need different query projections.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Cardinality {
    Alternate,
    Allele,
    Genotype,
    Unmapped,
}

#[derive(Clone, Debug)]
pub(crate) struct FormatField {
    pub name: std::sync::Arc<str>,
    pub slot: usize,
    pub kind: FieldType,
    pub width: Option<usize>,
    pub cardinality: Cardinality,
}
#[derive(Clone, Copy, Debug)]
pub(crate) enum Combine {
    Sum,
    FloatSum,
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

// Optional scalar medians in GenomicsDB's KnownFieldInitializer. They use
// the same Float32 representation as the required median fields, but need
// logical slots only. Never insert an absent column in the physical schema.
pub(crate) const OPTIONAL_MEDIANS: [&str; 2] = ["ClippingRankSum", "MQ"];

#[derive(Debug)]
pub(crate) struct QueryFields {
    // Expected name, storage type and shape after VidMapper flattening.
    shapes: HashMap<String, (FieldType, Option<usize>)>,
    slots: Vec<String>,
    pub extra: Vec<InfoField>,
    pub format_extra: Vec<FormatField>,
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
    // The compact reader may skip only fixed-width floating-point nulls.
    // Unknown and variable-width layouts keep the full encoding.
    pub(super) fn nullable_float_slots(&self) -> Option<Vec<usize>> {
        if !self.format_extra.is_empty()
            || self.extra.iter().any(|f| !matches!(f.kind, Combine::FloatSum))
        {
            return None;
        }
        let mut slots = Vec::new();
        for name in OPTIONAL_MEDIANS {
            if self.shapes.contains_key(name) {
                slots.push(self.slots.iter().position(|key| key == name)?);
            }
        }
        slots.extend(self.extra.iter().map(|f| f.slot));
        Some(slots)
    }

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
        slots.extend(OPTIONAL_MEDIANS.map(str::to_owned));
        let mut extra = Vec::new();
        let mut format_extra = Vec::new();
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
                Some("Flag") if is_info && !is_format => Char,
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
            // GenomicsDB KnownFieldInitializer gives RAW_MQ a default sum.
            // Official workspaces normally omit that default from vidmap.json.
            let operation = spec["VCF_field_combine_operation"]
                .as_str()
                .unwrap_or(if name == "RAW_MQ" { "sum" } else { "" });
            if name == "RAW_MQ" && (ty != Float32 || dimensions.len() != 1 || length != "1") {
                return Err(unsupported(name));
            }
            let flag = types[0] == "Flag";
            if flag && (!operation.is_empty() || dimensions.len() != 1 || length != "1") {
                return Err(unsupported(name));
            }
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
                    "A" | "R" | "G" | "PP" | "var" | "VAR" => None,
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
                    "DP" | "DP_FORMAT" | "GQ" | "MIN_DP" | "PS" => (Int32, "1"),
                    _ => {
                        if dimensions.len() != 1
                            || !operation.is_empty()
                            || length == "PP"
                            || (ty == Char && !matches!(length, "var" | "VAR"))
                            || shape.1.is_some_and(|n| n > 1 << 16)
                            || spec["disable_remap_missing_with_non_ref"] == true
                            || spec.get("vcf_name").is_some()
                            || slots.contains(&physical)
                            || !name.bytes().all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.'))
                        {
                            return Err(unsupported(name));
                        }
                        let cardinality = match length {
                            "A" => Cardinality::Alternate,
                            "R" => Cardinality::Allele,
                            "G" => Cardinality::Genotype,
                            _ => Cardinality::Unmapped,
                        };
                        format_extra.push(FormatField {
                            name: name.into(),
                            slot: slots.len(),
                            kind: ty,
                            width: shape.1,
                            cardinality,
                        });
                        slots.push(physical.clone());
                        (ty, length)
                    }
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
            if OPTIONAL_MEDIANS.contains(&name) {
                if (ty, length) != (Float32, "1")
                    || dimensions.len() != 1
                    || !matches!(operation, "" | "median")
                {
                    return Err(unsupported(name));
                }
                continue;
            }
            // The physical schema still includes these columns. For fields
            // with no operation BroadCombinedGVCFOperator emits no aggregate.
            if flag {
                continue;
            }
            if operation.is_empty()
                && dimensions.len() == 1
                && matches!(
                    name,
                    "AC" | "AF"
                        | "ALLELE_ID"
                        | "EVENT"
                        | "EVENTTYPE"
                        | "FractionInformativeReads"
                        | "JIDS"
                        | "RPA"
                        | "RU"
                        | "SoftClipRatio"
                        | "TargetedCaller"
                        | "AN"
                        | "FS"
                        | "HaplotypeScore"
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
                ("sum", 1, "1") if ty == Float32 => Combine::FloatSum,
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
            format_extra,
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
    pub info: Vec<ImportField>,
    pub indices: HashMap<Vec<u8>, usize>,
    pub filters: HashMap<Vec<u8>, i32>,
    pub format: Vec<usize>,
    pub allowed_format: u16,
    pub format_extra: Vec<FormatField>,
    pub format_indices: HashMap<Vec<u8>, usize>,
}

pub(crate) struct ImportField {
    pub kind: FieldType,
    pub length: Option<usize>,
    pub alt_count: bool,
    pub matrix: Option<([u8; 2], AlleleValues)>,
    pub missing: Vec<u8>,
}

impl ImportLayout {
    pub fn from_vid_map(path: &Path, vid: &str) -> io::Result<(Self, ArraySchema)> {
        use super::variant_array_schema::{build_tiledb_array_schema, Field};
        let mapping: Value = serde_json::from_str(vid).map_err(invalid)?;
        let fields = mapping["fields"]
            .as_array()
            .ok_or_else(|| invalid("Missing GenomicsDB field declarations"))?;
        let projection = QueryFields::parse(fields)?;
        let mut layout = Self {
            info: Vec::new(),
            indices: HashMap::new(),
            filters: HashMap::new(),
            format: Vec::new(),
            allowed_format: 0,
            format_extra: Vec::new(),
            format_indices: HashMap::new(),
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
                if let Some(index) = format_names.iter().position(|&n| n == name) {
                    layout.format.push(index);
                    layout.allowed_format |= 1 << index;
                } else {
                    let index = layout.format_extra.len();
                    let spec = projection.format_extra.get(index)
                        .filter(|f| &*f.name == name)
                        .ok_or_else(|| unsupported(name))?;
                    layout.format_extra.push(spec.clone());
                    layout.format_indices.insert(name.as_bytes().to_vec(), index);
                    layout.format.push(format_names.len() + index);
                }
                format.push(field);
            }
            if class("INFO") {
                if length.is_some_and(|n| n > 1 << 16) {
                    return Err(unsupported(name));
                }
                let missing = match kind {
                    FieldType::Int32 => i32::MAX.to_le_bytes().repeat(length.unwrap_or(0)),
                    FieldType::Float32 => f32::MAX.to_le_bytes().repeat(length.unwrap_or(0)),
                    FieldType::Char if length.is_none() => Vec::new(),
                    // TileDB's null sentinel for one signed char.
                    FieldType::Char if spec["type"][0] == "Flag" => vec![i8::MAX as u8],
                    _ => return Err(unsupported(name)),
                };
                let alt_count = spec["length"][0]["variable_length_descriptor"] == "A";
                layout
                    .indices
                    .insert(name.as_bytes().to_vec(), layout.info.len());
                layout.info.push(ImportField {
                    kind,
                    length,
                    alt_count,
                    matrix: matrix.map(|(separators, values, _)| (separators, values)),
                    missing,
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
        // This checks the VID names, storage order, types and cardinalities
        // before any partition can reuse the validated schema.
        projection.bind(&schema)?;
        Ok((layout, schema))
    }
}

#[cfg(test)]
mod raw_mq_tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn official_raw_mq_without_explicit_operation_keeps_a_float_sum_slot() {
        let mapping = json!([{
            "name": "RAW_MQ", "type": ["Float"], "vcf_field_class": ["INFO"],
            "length": [{"variable_length_descriptor": "1"}]
        }]);
        let fields = QueryFields::parse(mapping.as_array().unwrap()).unwrap();
        assert_eq!(fields.shapes["RAW_MQ"], (FieldType::Float32, Some(1)));
        assert_eq!(fields.extra.len(), 1);
        assert!(matches!(fields.extra[0].kind, Combine::FloatSum));
        assert_eq!(fields.slots[fields.extra[0].slot], "RAW_MQ");
    }

    #[test]
    fn raw_mq_does_not_silently_accept_integer_or_vector_storage() {
        for (ty, length) in [("Integer", "1"), ("Float", "2")] {
            let mapping = json!([{
                "name": "RAW_MQ", "type": [ty], "vcf_field_class": ["INFO"],
                "length": [{"variable_length_descriptor": length}]
            }]);
            assert!(QueryFields::parse(mapping.as_array().unwrap()).is_err());
        }
    }
}

#[cfg(test)]
mod depth_layout_tests {
    use super::*;
    use super::super::variant_array_schema::{build_tiledb_array_schema, Field};
    use serde_json::json;

    #[test]
    fn format_only_dp_keeps_its_physical_known_field_name() {
        let mapping = json!([{"name":"DP", "type":["Integer"],
            "vcf_field_class":["FORMAT"], "length":[{"variable_length_descriptor":"1"}]}]);
        let fields = QueryFields::parse(mapping.as_array().unwrap()).unwrap();
        let dp = Field { name: "DP", data_type: FieldType::Int32, length: Some(1) };
        let schema = build_tiledb_array_schema(Path::new("/array"), false, &[], &[dp]).unwrap();
        let bindings = fields.bind(&schema).unwrap();
        let physical = schema.attributes().iter().position(|name| name == "DP");
        let slot = |name| fields.slots.iter().position(|field| field == name).unwrap();
        assert_eq!(bindings[slot("DP")], physical);
        // GenomicsDB only creates DP_FORMAT when INFO and FORMAT share DP.
        // Rebinding a FORMAT-only physical DP to DP_FORMAT changes exports.
        assert_eq!(bindings[slot("DP_FORMAT")], None);
        assert_eq!(fields.shapes.len(), schema.attributes().len());
    }

    #[test]
    fn shared_dp_keeps_distinct_info_and_format_columns() {
        let mapping = json!([{"name":"DP", "type":["Integer"],
            "vcf_field_class":["INFO","FORMAT"], "length":[{"variable_length_descriptor":"1"}]}]);
        let fields = QueryFields::parse(mapping.as_array().unwrap()).unwrap();
        let dp = Field { name: "DP", data_type: FieldType::Int32, length: Some(1) };
        let schema = build_tiledb_array_schema(Path::new("/array"), false, &[dp], &[dp]).unwrap();
        let bindings = fields.bind(&schema).unwrap();
        for name in ["DP", "DP_FORMAT"] {
            let logical = fields.slots.iter().position(|field| field == name).unwrap();
            assert_eq!(bindings[logical], schema.attributes().iter().position(|field| field == name));
        }
    }

    #[test]
    fn imported_cells_preserve_format_only_depth_values_and_missing_sentinel() {
        use crate::vcf::vcf2binary::{ProjectedCell, ProjectedScratch, VCF2Binary};
        let mapping = json!({"fields":[
            {"name":"ID","type":["String"],"vcf_field_class":[],"length":[{"variable_length_descriptor":"var"}]},
            {"name":"AD","type":["Integer"],"vcf_field_class":["FORMAT"],"length":[{"variable_length_descriptor":"R"}]},
            {"name":"DP","type":["Integer"],"vcf_field_class":["FORMAT"],"length":[{"variable_length_descriptor":"1"}]},
            {"name":"GT","type":["Integer"],"vcf_field_class":["FORMAT"],"length":[{"variable_length_descriptor":"PP"}]},
            {"name":"PL","type":["Integer"],"vcf_field_class":["FORMAT"],"length":[{"variable_length_descriptor":"G"}]}
        ]});
        let (layout, schema) = ImportLayout::from_vid_map(Path::new("/array"), &mapping.to_string()).unwrap();
        let dp = schema.attributes().iter().position(|name| name == "DP").unwrap();
        assert!(!schema.attributes().iter().any(|name| name == "DP_FORMAT"));
        let converter = VCF2Binary::new(0, true).unwrap();
        let mut scratch = ProjectedScratch::default();
        let mut cell = ProjectedCell::default();
        for (row, (value, expected)) in [("10", 10_i32), ("20", 20), ("0", 0), (".", i32::MAX)].into_iter().enumerate() {
            let line = format!("test\t10\t.\tA\tC,<NON_REF>\t.\tPASS\t.\tGT:AD:DP:PL\t0/1:8,2,0:{value}:100,0,100,110,110,110");
            converter.convert_projected_record(row as i64, b"test", line.as_bytes(), &layout, &mut scratch, &mut cell).unwrap();
            // END is emitted separately by the loader; all other attributes
            // retain physical schema order in the pending cell payload.
            assert_eq!(cell.fields().len() + 1, schema.attributes().len());
            assert_eq!(cell.fields().nth(dp - 1).unwrap(), expected.to_le_bytes());
        }
    }
}
