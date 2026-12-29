//! MAF output for annotated segments and variants.
#[path = "MafOutputRendererConstants.rs"]
mod constants;
use self::constants::{DEFAULT_FIELDS, OUTPUT_FIELD_NAME_MAP};
use super::{
    engine::GENCODE_FIELDS,
    options::*,
    render::{ordered_keys, META_FIELDS, SOURCE_FIELDS},
    simple::Annotations,
    user, HtsResult, ParsedArguments,
};
use crate::variant_walker_base_native::internal;
use ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

#[derive(Clone)]
enum Value {
    Literal(String),
    Field(usize),
}
pub(super) struct MafOutputRenderer {
    writer: BufWriter<File>,
    columns: Vec<(String, Value)>,
    manual: Vec<String>,
    prefix: String,
    source: String,
    hasWrittenHeader: bool,
}
fn put(entries: &mut Vec<(String, Value)>, name: &str, value: Value) {
    if let Some(slot) = entries.iter_mut().find(|x| x.0 == name) {
        slot.1 = value;
    } else {
        entries.push((name.to_owned(), value));
    }
}
fn aliases(key: &str) -> impl Iterator<Item = &'static str> + '_ {
    OUTPUT_FIELD_NAME_MAP
        .iter()
        .filter_map(move |&(out, fields)| fields.contains(&key).then_some(out))
}
pub(super) fn sanitize(value: &str) -> String {
    value.replace('\t', "_%09_").replace('\n', "_%0A_")
}
fn stamp() -> HtsResult<String> {
    let date = rupicard_jdk::java::util::date::now_string();
    let parts: Vec<_> = date.split_ascii_whitespace().collect();
    let [_, _, day, time, _, year] = parts.as_slice() else {
        return Err(internal("Invalid system date"));
    };
    let mut clock = time.split(':');
    let h = clock.next().unwrap_or("").parse::<u8>().map_err(internal)?;
    let minute = clock.next().ok_or_else(|| internal("Missing minutes"))?;
    let second = clock.next().ok_or_else(|| internal("Missing seconds"))?;
    // GATK uses yyyymmdd'T'hhmmss: both lowercase mm runs are minutes.
    Ok(format!(
        "{year}{minute}{day}T{:02}{minute}{second}",
        (h + 11) % 12 + 1
    ))
}
impl MafOutputRenderer {
    pub fn new(
        args: &ParsedArguments<'_>,
        path: &str,
        mut lines: Vec<VCFMetadataLine>,
        source: &str,
        exclude: &[&str],
        a: Annotations,
    ) -> HtsResult<Self> {
        let (mut columns, manual) =
            initializeDefaultMapWithKeys(args, &a.gencode, &a.defaults, &[]);
        let mut extras = Vec::new();
        for (i, field) in SOURCE_FIELDS.iter().enumerate() {
            put(
                &mut extras,
                &format!("{}{field}", a.gencode),
                Value::Field(i),
            );
        }
        for (i, field) in META_FIELDS.iter().enumerate() {
            put(&mut extras, field, Value::Field(SOURCE_FIELDS.len() + i));
        }
        for key in ordered_keys(args, ANNOTATION_OVERRIDES_LONG_NAME) {
            if let Some(v) = a.overrides.get(key) {
                put(&mut extras, key, Value::Literal(v.clone()));
            }
        }
        resolve_aliases(&mut columns, extras);
        columns.retain(|(name, _)| !exclude.contains(&name.as_str()));
        for (name, value) in &mut columns {
            if let Value::Literal(v) = value {
                if name == "Chromosome"
                    && v == crate::funcotate_segments::shared::HG38_MITOCHONDRIAL_CONTIG_NAME
                {
                    *v = crate::funcotate_segments::shared::B37_MITOCHONDRIAL_CONTIG_NAME.into();
                }
                *v = sanitize(v);
            }
        }
        let mut prefix = String::from("#version 2.4\n##\n## fileformat=VCFv4.2\n");
        // GATKVariantContextUtils supplies a Java HashSet containing the
        // source and command line. FuncotatorEngine preserves its order in
        // the LinkedHashSet given to the MAF renderer.
        lines.sort_by_key(|line| {
            let hash = line.hashCode() as u32;
            (hash ^ (hash >> 16)) & 15
        });
        for line in lines {
            prefix.push_str("## ");
            prefix.push_str(&line.toString().map_err(internal)?);
            prefix.push('\n');
        }
        Ok(Self {
            writer: BufWriter::new(File::create(path).map_err(user)?),
            columns,
            manual,
            prefix,
            source: source.to_owned(),
            hasWrittenHeader: false,
        })
    }
    fn writeHeader(&mut self) -> HtsResult<()> {
        writeln!(
            self.writer,
            "{}##  Funcotator 4.7.0.0 | Date {} | {}",
            self.prefix,
            stamp()?,
            self.source
        )
        .map_err(user)?;
        let names = self
            .columns
            .iter()
            .map(|c| c.0.as_str())
            .chain(self.manual.iter().map(String::as_str))
            .collect::<Vec<_>>();
        writeln!(self.writer, "{}", names.join("\t")).map_err(user)?;
        self.hasWrittenHeader = true;
        Ok(())
    }
    pub fn write(&mut self, fields: &[&str]) -> HtsResult<()> {
        if !self.hasWrittenHeader {
            self.writeHeader()?;
        }
        for (i, (_, entry)) in self.columns.iter().enumerate() {
            if i != 0 {
                self.writer.write_all(b"\t").map_err(user)?;
            }
            let value = match entry {
                Value::Literal(s) => s.as_str(),
                Value::Field(j) => fields[*j],
            };
            if value.contains(['\t', '\n']) {
                self.writer
                    .write_all(sanitize(value).as_bytes())
                    .map_err(user)?;
            } else {
                self.writer.write_all(value.as_bytes()).map_err(user)?;
            }
        }
        self.writer.write_all(b"\n").map_err(user)
    }
    pub fn close(mut self) -> HtsResult<()> {
        if !self.hasWrittenHeader {
            self.columns
                .retain(|(_, value)| matches!(value, Value::Literal(_)));
            self.writeHeader()?;
        }
        self.writer.flush().map_err(user)
    }
}

fn initializeDefaultMapWithKeys(
    args: &ParsedArguments<'_>,
    prefix: &str,
    defaults: &std::collections::BTreeMap<String, String>,
    fields: &[String],
) -> (Vec<(String, Value)>, Vec<String>) {
    let mut columns: Vec<(String, Value)> = DEFAULT_FIELDS
        .iter()
        .map(|&name| {
            let default = match name {
                "Strand" => "+",
                "tumor_f" | "t_alt_count" | "t_ref_count" | "n_alt_count" | "n_ref_count" => "",
                _ => crate::funcotate_segments::shared::UNKNOWN_VALUE_STRING,
            };
            (name.to_owned(), Value::Literal(default.to_owned()))
        })
        .collect();
    for field in GENCODE_FIELDS {
        let key = format!("{}{field}", prefix);
        if aliases(&key).next().is_none() {
            put(
                &mut columns,
                &key,
                Value::Literal(crate::funcotate_segments::shared::UNKNOWN_VALUE_STRING.into()),
            );
        }
    }
    for key in fields {
        if aliases(key).next().is_none() && !columns.iter().any(|(k, _)| k == key) {
            columns.push((
                key.clone(),
                Value::Literal(crate::funcotate_segments::shared::UNKNOWN_VALUE_STRING.into()),
            ))
        }
    }
    let mut manual = Vec::new();
    for key in ordered_keys(args, ANNOTATION_DEFAULTS_LONG_NAME) {
        let Some(value) = defaults.get(key) else {
            continue;
        };
        if let Some(pair) = columns.iter_mut().find(|p| p.0 == key) {
            pair.1 = Value::Literal(value.clone());
            continue;
        }
        let mut found = false;
        for target in aliases(key) {
            put(&mut columns, target, Value::Literal(value.clone()));
            found = true;
        }
        if !found && !manual.iter().any(|k| k == key) {
            manual.push(key.to_string());
        }
    }
    for key in ["Score", "BAM_File"] {
        put(&mut columns, key, Value::Literal("NA".into()));
    }

    (columns, manual)
}
fn resolve_aliases(columns: &mut Vec<(String, Value)>, mut extras: Vec<(String, Value)>) {
    for &(key, names) in OUTPUT_FIELD_NAME_MAP {
        if let Some(i) = names
            .iter()
            .find_map(|&field| extras.iter().position(|e| e.0 == field))
        {
            put(columns, key, extras.remove(i).1);
        }
    }
    for (key, value) in extras {
        put(columns, &key, value);
    }
}

// The variant writer compiles field aliases once. Unlike segment rendering,
// a zero-row variant output is required to retain the default MAF columns.
use super::{exception, tn_pair};
#[path = "CustomMafFuncotationCreator.rs"]
mod counts;
pub(super) mod variants {
    use super::constants::VARIANT_CLASSIFICATION_MAP;
    use super::counts::{
        createCustomMafCountFields, createCustomMafDbSnpFields, COUNT_FIELD_NAMES,
        MAF_DBSNP_VAL_STATUS_FIELD,
    };
    use super::*;
    use crate::funcotate_segments::{
        engine,
        sample_pair::extractPossibleTumorNormalPairs,
        tn_pair::TumorNormalPair,
        variant::{
            self, args,
            factory::{DataSourceFuncotationFactory, Factory, Source},
            table::{Format, TableSchema},
            GencodeFuncotation, Site,
        },
    };
    use crate::variant_walker_base_native::getDefaultToolVCFHeaderLines;
    use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext as VC, vcf::VCFHeader};
    use std::collections::BTreeMap;
    pub(in crate::funcotate_segments) struct Renderer {
        out: MafOutputRenderer,
        empty_columns: Vec<(String, Value)>,
        pub(in crate::funcotate_segments) factory: DataSourceFuncotationFactory,
        pairs: Vec<TumorNormalPair>,
        info: Vec<String>,
        missing_gencode: Vec<String>,
        tables: Vec<Factory>,
        table_columns: usize,
        dbsnp: Option<TableSchema>,
    }

    fn mafTransform(key: &str, value: &str) -> String {
        match key {
            "Variant_Classification" => VARIANT_CLASSIFICATION_MAP
                .iter()
                .find_map(|(a, b)| (*a == value).then_some(*b))
                .unwrap_or(value)
                .to_owned(),
            "Chromosome"
                if value == crate::funcotate_segments::shared::HG38_MITOCHONDRIAL_CONTIG_NAME =>
            {
                crate::funcotate_segments::shared::B37_MITOCHONDRIAL_CONTIG_NAME.into()
            }
            "Other_Transcripts" => {
                let mut text = value.replace('/', "|");
                for &(a, b) in VARIANT_CLASSIFICATION_MAP {
                    if text.contains(a) {
                        text = text.replace(a, b)
                    }
                }
                text
            }
            _ => value.to_owned(),
        }
    }
    impl Renderer {
        pub fn new(
            args: &ParsedArguments<'_>,
            header: &VCFHeader,
            version: &str,
            mode: &str,
            sources: Vec<Source>,
            mut defaults: BTreeMap<String, String>,
            mut overrides: BTreeMap<String, String>,
        ) -> HtsResult<Self> {
            let pairs = extractPossibleTumorNormalPairs(header);
            if pairs.len() > 1 {
                return Err(user(format!("Bad input: Input files with more than one tumor normal pair are currently not supported.  Found: {}",pairs.iter().map(ToString::to_string).collect::<Vec<_>>().join("; "))));
            }
            let prefix = format!("Gencode_{version}_");
            let factory =
                DataSourceFuncotationFactory::initializeAnnotationOverrides(&prefix, &overrides);
            engine::getUnaccountedForAnnotations(&mut defaults, &prefix);
            engine::getUnaccountedForAnnotations(&mut overrides, &prefix);
            let info = header
                .getInfoHeaderLines()
                .into_iter()
                .map(|line| line.getID().to_string())
                .collect::<Vec<_>>();
            let mut tables = sources
                .into_iter()
                .map(|source| {
                    Factory::new(
                        source,
                        &overrides,
                        &std::collections::HashSet::new(),
                        Format::Maf,
                    )
                })
                .collect::<HtsResult<Vec<_>>>()?;
            tables.sort_by(|a, b| a.getInfoString().cmp(b.getInfoString()));
            let mut fields = Vec::new();
            let mut source = format!("Gencode {version} {mode}");
            let mut dbsnp = None;
            for table in &tables {
                let source_name = table
                    .getInfoString()
                    .split_once(' ')
                    .map_or(table.getInfoString(), |(name, _)| name);
                if source_name.starts_with(constants::DBSNP_DS_NAME) {
                    // The last generated custom annotation for the same key wins.
                    dbsnp = Some(TableSchema::new(
                        source_name,
                        table.getSupportedFuncotationFields(),
                        GENCODE_FIELDS.len() + fields.len(),
                    ));
                }
                source.push_str(" | ");
                source.push_str(table.getInfoString());
                for field in table.getSupportedFuncotationFields() {
                    defaults.remove(field);
                    overrides.remove(field);
                    fields.push(field.clone())
                }
            }
            let table_columns = fields.len();
            let (columns, manual) = initializeDefaultMapWithKeys(args, &prefix, &defaults, &fields);
            let createMafCompliantOutputMap = |empty: bool| {
                let mut columns = columns.clone();
                let mut extras = Vec::new();
                if !empty {
                    for (i, field) in GENCODE_FIELDS.iter().enumerate() {
                        put(&mut extras, &format!("{prefix}{field}"), Value::Field(i));
                    }
                    for (i, name) in fields
                        .iter()
                        .chain(info.iter())
                        .map(String::as_str)
                        .chain(COUNT_FIELD_NAMES)
                        .chain(dbsnp.as_ref().map(|_| MAF_DBSNP_VAL_STATUS_FIELD))
                        .enumerate()
                    {
                        put(&mut extras, name, Value::Field(GENCODE_FIELDS.len() + i));
                    }
                }
                for key in ordered_keys(args, ANNOTATION_OVERRIDES_LONG_NAME) {
                    if let Some(value) = overrides.get(key) {
                        put(&mut extras, key, Value::Literal(value.clone()))
                    }
                }
                resolve_aliases(&mut columns, extras);
                let exclude = args.values("exclude-field");
                columns.retain(|(k, _)| !exclude.contains(k));
                for (name, val) in &mut columns {
                    if let Value::Literal(v) = val {
                        *v = mafTransform(name, v);
                    }
                }
                columns
            };
            let output_columns = createMafCompliantOutputMap(false);
            let empty_columns = createMafCompliantOutputMap(true);
            let mut missing_gencode = vec![
                crate::funcotate_segments::shared::UNKNOWN_VALUE_STRING
                    .to_owned();
                GENCODE_FIELDS.len()
            ];
            for (name, field) in &output_columns {
                if let Value::Field(i) = field {
                    if let Some(missing) = missing_gencode.get_mut(*i) {
                        if let Some((_, Value::Literal(v))) =
                            empty_columns.iter().find(|(k, _)| k == name)
                        {
                            missing.clone_from(v);
                        }
                    }
                }
            }
            let mut lines = Vec::new();
            getDefaultToolVCFHeaderLines(&mut lines, args, "Funcotator", args::OPTIONS)?;
            lines.sort_by_key(|line| {
                let h = line.hashCode() as u32;
                (h ^ (h >> 16)) & 15
            });
            let mut prefix = String::from("#version 2.4\n##\n");
            for line in header.getMetaDataInInputOrder().into_iter().chain(lines) {
                prefix.push_str("## ");
                prefix.push_str(&line.toString().map_err(internal)?);
                prefix.push('\n');
            }
            let path = args.get("output").unwrap_or_default();
            let out = MafOutputRenderer {
                writer: BufWriter::new(File::create(path).map_err(user)?),
                columns: output_columns,
                manual,
                prefix,
                source,
                hasWrittenHeader: false,
            };
            Ok(Self {
                out,
                empty_columns,
                factory,
                pairs,
                tables,
                table_columns,
                dbsnp,
                missing_gencode,
                info,
            })
        }
        pub fn prepare<'a, 't: 'a>(
            &mut self, vc: &VC, lookahead: i32,
            rows: impl Iterator<Item = &'a GencodeFuncotation<'t>>,
        ) -> HtsResult<()> {
            let mut rows = rows;
            for table in &mut self.tables {
                table.prepare(vc, lookahead)?;
                if let Factory::Cosmic(factory) = table {
                    for row in rows.by_ref() {
                        factory.addGencode(row);
                    }
                    factory.createFuncotationsOnVariant(vc)?;
                }
            }
            Ok(())
        }
        pub fn createFuncotationsFromMetadata(&self, vc: &VC) -> HtsResult<Vec<String>> {
            for key in vc.getAttributes().keys() {
                if !self.info.contains(key) {
                    return Err(user(format!("Not all attributes in the variant context appear in the metadata: {key} .... Please add these attributes to the input metadata (e.g. VCF Header).")));
                }
            }
            Ok(self
                .info
                .iter()
                .map(|name| vc.getAttributeAsString(name, "").unwrap_or_default())
                .collect())
        }
        pub fn write(
            &mut self,
            vc: &VC,
            site: &Site<'_>,
            items: &[GencodeFuncotation<'_>],
            alt: usize,
            mode: &str,
            compatible: bool,
            ids: &[(&str, &str)],
            info: &[String],
        ) -> HtsResult<()> {
            if site.alt == "*" {
                return Ok(());
            }
            let counts = createCustomMafCountFields(vc, &self.pairs, alt)?;
            let selected = &items[..if mode == "ALL" {
                items.len()
            } else {
                items.len().min(1)
            }];
            for &(id, gene) in ids {
                let mut values = Vec::with_capacity(
                    GENCODE_FIELDS.len()
                        + self.table_columns
                        + info.len()
                        + counts.len()
                        + usize::from(self.dbsnp.is_some()),
                );
                let table_values = self
                    .tables
                    .iter()
                    .flat_map(|table| table.render(id, gene, alt).split('\t'));
                let Some(item) = selected.iter().find(|t| t.id() == id) else {
                    values.extend(self.missing_gencode.iter().map(String::as_str));
                    values.extend(table_values);
                    values.extend(info.iter().chain(counts.iter()).map(String::as_str));
                    if let Some(schema) = &self.dbsnp {
                        let status =
                            createCustomMafDbSnpFields(&schema.row(&values)).unwrap_or_default();
                        values.push(status);
                    }
                    self.out.write(&values)?;
                    continue;
                };
                let others = items
                    .iter()
                    .filter(|other| other.id() != item.id())
                    .map(|r| r.condense())
                    .collect::<Vec<_>>()
                    .join("/");
                let (start, end) = (site.start.to_string(), site.end.to_string());
                let context = if site.kind == "NA"
                    && item.tx.is_none()
                    && site.reference.len() > 1
                    && site.start > 10
                {
                    &site.context.as_str()[1..]
                } else {
                    site.context.as_str()
                };
                let mut fields = [
                    item.gene(),
                    site.assembly,
                    site.chromosome,
                    &start,
                    &end,
                    item.classification,
                    item.secondary,
                    site.kind,
                    site.reference,
                    site.reference,
                    site.alt,
                    &site.change,
                    item.id(),
                    if site.kind == "NA" && item.tx.is_some() {
                        "+"
                    } else {
                        item.strand()
                    },
                    &item.exon,
                    &item.position,
                    &item.cdna,
                    &item.codon,
                    item.protein.as_deref().unwrap_or(""),
                    &site.gc,
                    context,
                    &others,
                ];
                if compatible {
                    self.factory.setOverrideValuesInFuncotations(&mut fields)
                }
                let classification = mafTransform("Variant_Classification", fields[5]);
                let other = mafTransform("Other_Transcripts", fields[21]);
                fields[5] = &classification;
                fields[21] = &other;
                let (new_start, new_end);
                // adjustIndelAlleleInformationForMafOutput runs after aliases.
                if matches!(fields[7], "INS" | "DEL") {
                    let start = fields[3].parse::<i32>().map_err(internal)?;
                    let (r, a) = (fields[8].len(), fields[10].len());
                    if r < a {
                        fields[10] = fields[10]
                            .get(r..)
                            .ok_or_else(|| variant::unsupported("non-ASCII insertion"))?;
                        fields[8] = "-";
                        fields[9] = "-";
                        new_end = (start + 1).to_string();
                        fields[4] = &new_end;
                    } else if r > a {
                        fields[8] = fields[8]
                            .get(a..)
                            .ok_or_else(|| variant::unsupported("non-ASCII deletion"))?;
                        fields[9] = fields[9]
                            .get(a..)
                            .ok_or_else(|| variant::unsupported("inconsistent deletion allele"))?;
                        fields[10] = "-";
                        new_start = (start + 1).to_string();
                        new_end = (start + r as i32 - 1).to_string();
                        fields[3] = &new_start;
                        fields[4] = &new_end;
                    }
                }
                values.extend(fields);
                values.extend(table_values);
                values.extend(info.iter().chain(counts.iter()).map(String::as_str));
                if let Some(schema) = &self.dbsnp {
                    let status =
                        createCustomMafDbSnpFields(&schema.row(&values)).unwrap_or_default();
                    values.push(status);
                }
                self.out.write(&values)?;
            }
            Ok(())
        }
        pub fn close(mut self) -> HtsResult<()> {
            if !self.out.hasWrittenHeader {
                self.out.columns = self.empty_columns;
                self.out.writeHeader()?;
            }
            let closed = self.out.close();
            for table in &mut self.tables {
                table.close()?
            }
            closed
        }
    }
}
