//! GenomicsDB VidMapExtensions and GATKGenomicsDBUtils.updateImportProtobufVidMapping.
use super::{invalid, quoted, HashMap, VCFMetadataLine};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFCompoundHeaderLine, VCFHeaderLineCount, VCFHeaderLineType,
};
use std::io;

const CLASSES: [&str; 3] = ["FILTER", "INFO", "FORMAT"];

struct Field {
    name: String,
    original: Option<String>,
    kind: &'static str,
    length: String,
    classes: Vec<&'static str>,
}

fn get_vcf_header_length(line: &VCFCompoundHeaderLine) -> io::Result<String> {
    if line.getType() == VCFHeaderLineType::String {
        return Ok("var".into());
    }
    Ok(match line.getCountType() {
        VCFHeaderLineCount::UNBOUNDED => "VAR".to_owned(),
        VCFHeaderLineCount::INTEGER => {
            let n = line.getCount().map_err(invalid)?;
            if n == 0 && line.getType() == VCFHeaderLineType::Flag {
                "1".into()
            } else {
                n.to_string()
            }
        }
        symbol => symbol.name().to_owned(),
    })
}

impl Field {
    fn render(&self) -> String {
        let name = self.name.as_str();
        let mut kinds = vec![self.kind];
        let mut lengths = vec![self.length.as_str()];
        let mut combine = None;
        let histogram = matches!(
            name,
            "AS_RAW_BaseQRankSum" | "AS_RAW_MQRankSum" | "AS_RAW_ReadPosRankSum"
        );
        let specific = self.classes.contains(&"INFO")
            && (histogram
                || matches!(
                    name,
                    "AS_RAW_MQ" | "AS_SB_TABLE" | "AS_QUALapprox" | "AS_VarDP"
                ))
            || matches!(name, "AS_RAW_MQ" | "AS_QUALapprox");
        if specific {
            lengths = vec!["R", "var"];
            if histogram {
                kinds = vec!["float", "int"];
                combine = Some("histogram_sum");
            } else {
                kinds = vec![if name == "AS_RAW_MQ" { "float" } else { "int" }];
                combine = Some("element_wise_sum");
            }
        }
        let combine = match name {
            "RAW_MQandDP" | "RAW_GT_COUNT" | "HAPCOMP" | "HAPDOM" => Some("element_wise_sum"),
            "MQ_DP" | "QUALapprox" | "VarDP" | "TREE_SCORE" | "ASSEMBLED_HAPS"
            | "FILTERED_HAPS" => Some("sum"),
            _ => combine,
        };
        let list = |items: &[&str]| {
            items
                .iter()
                .map(|s| quoted(s))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let mut json = format!(
            "{{\n    \"name\": {},\n    \"type\": [{}]",
            quoted(name),
            list(&kinds)
        );
        if !self.classes.is_empty() {
            json.push_str(&format!(
                ",\n    \"vcf_field_class\": [{}]",
                list(&self.classes)
            ));
        }
        json.push_str(",\n    \"length\": [");
        for (i, v) in lengths.iter().enumerate() {
            if i != 0 {
                json.push_str(", ");
            }
            json.push_str(&format!(
                "{{\n      \"variable_length_descriptor\": {}\n    }}",
                quoted(v)
            ));
        }
        json.push(']');
        if specific {
            json.push_str(",\n    \"vcf_delimiter\": [\"|\", \",\"]");
        }
        if let Some(op) = combine {
            json.push_str(&format!(
                ",\n    \"VCF_field_combine_operation\": {}",
                quoted(op)
            ));
        }
        if let Some(original) = &self.original {
            json.push_str(&format!(",\n    \"vcf_name\": {}", quoted(original)));
        }
        if matches!(name, "AS_RAW_MQ" | "AS_SB_TABLE") {
            json.push_str(",\n    \"disable_remap_missing_with_non_ref\": true");
        }
        json.push_str("\n  }");
        json
    }
}

pub(super) fn generate_vid_map_from_merged_header(
    lines: &[VCFMetadataLine],
) -> io::Result<(Vec<(String, i32)>, String)> {
    let mut dictionary = Vec::new();
    let mut fields = vec![Field {
        name: "ID".into(),
        original: None,
        kind: "char",
        length: "var".into(),
        classes: vec![],
    }];
    // The first earlier declaration in FILTER, INFO, FORMAT order determines
    // whether to share its physical field or give the new one a class suffix.
    let mut indices: HashMap<&str, [Option<usize>; 3]> = HashMap::new();
    for line in lines {
        let Some(id) = line.getID() else {
            continue;
        };
        let (class, kind, length) = match line {
            VCFMetadataLine::Filter(_) => (0, "Integer", "1".to_owned()),
            VCFMetadataLine::Info(info) => (1, info.getType().name(), get_vcf_header_length(info)?),
            VCFMetadataLine::Format(_) if id == "GT" => (2, "int", "PP".to_owned()),
            VCFMetadataLine::Format(fmt) => (2, fmt.getType().name(), get_vcf_header_length(fmt)?),
            VCFMetadataLine::Contig(contig) => {
                let size = contig
                    .getSAMSequenceRecord()
                    .map_err(invalid)?
                    .getSequenceLength();
                dictionary.push((id.to_owned(), size));
                continue;
            }
            _ => continue,
        };
        let prev = indices.entry(id).or_default();
        if prev[class].is_some() {
            eprintln!("GenomicsDB: org.genomicsdb.importer.extensions.VidMapExtensions VCF header has 2 lines with the same field name {id} and header line type <{}> -- only the first line is considered by GenomicsDB",CLASSES[class]);
            continue;
        }
        let (name, original) = if let Some(&other) = prev.iter().flatten().next() {
            let old = &mut fields[other];
            if old.kind == kind && old.length == length {
                old.classes.push(CLASSES[class]);
                prev[class] = Some(other);
                continue;
            }
            (format!("{id}_{}", CLASSES[class]), Some(id.to_owned()))
        } else {
            (id.to_owned(), None)
        };
        prev[class] = Some(fields.len());
        fields.push(Field {
            name,
            original,
            kind,
            length,
            classes: vec![CLASSES[class]],
        });
    }
    {
        // Match the resolved VidMapper types, dimensions, classes and order.
        // ID precedes LowQual, making the latter's global index one.
        const GERM_LINE: &[(&str, &str, &str, &[&str])] = &[
            ("ID", "char", "var", &[]),
            ("LowQual", "Integer", "1", &["FILTER"]),
            ("AD", "Integer", "R", &["FORMAT"]),
            ("DP", "Integer", "1", &["FORMAT", "INFO"]),
            ("GQ", "Integer", "1", &["FORMAT"]),
            ("GT", "int", "PP", &["FORMAT"]),
            ("MIN_DP", "Integer", "1", &["FORMAT"]),
            ("PGT", "String", "var", &["FORMAT"]),
            ("PID", "String", "var", &["FORMAT"]),
            ("PL", "Integer", "G", &["FORMAT"]),
            ("PS", "Integer", "1", &["FORMAT"]),
            ("SB", "Integer", "4", &["FORMAT"]),
            ("BaseQRankSum", "Float", "1", &["INFO"]),
            ("END", "Integer", "1", &["INFO"]),
            ("ExcessHet", "Float", "1", &["INFO"]),
            ("InbreedingCoeff", "Float", "1", &["INFO"]),
            ("MLEAC", "Integer", "A", &["INFO"]),
            ("MLEAF", "Float", "A", &["INFO"]),
            ("MQRankSum", "Float", "1", &["INFO"]),
            ("RAW_MQandDP", "Integer", "2", &["INFO"]),
            ("ReadPosRankSum", "Float", "1", &["INFO"]),
        ];
        if fields.len() != GERM_LINE.len()
            || !fields.iter().zip(GERM_LINE).all(|(f, &spec)| {
                f.original.is_none()
                    && (
                        f.name.as_str(),
                        f.kind,
                        f.length.as_str(),
                        f.classes.as_slice(),
                    ) == spec
            })
        {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "Unsupported germline gVCF header for Rust storage",
            ));
        }
    }
    if dictionary.is_empty() {
        return Err(invalid("The merged vcf header has no sequence dictionary. Please provide a header that contains a sequence dictionary."));
    }
    let mut json = String::from("{\n  \"fields\": [");
    for (i, field) in fields.iter().enumerate() {
        if i != 0 {
            json.push_str(", ");
        }
        json.push_str(&field.render());
    }
    json.push_str("],\n  \"contigs\": [");
    let mut offset = 0_i64;
    for (i, (name, length)) in dictionary.iter().enumerate() {
        if i != 0 {
            json.push_str(", ");
        }
        json.push_str(&format!("{{\n    \"name\": {},\n    \"length\": \"{length}\",\n    \"tiledb_column_offset\": \"{offset}\"\n  }}",quoted(name)));
        offset += i64::from(*length);
    }
    json.push_str("]\n}");
    Ok((dictionary, json))
}
