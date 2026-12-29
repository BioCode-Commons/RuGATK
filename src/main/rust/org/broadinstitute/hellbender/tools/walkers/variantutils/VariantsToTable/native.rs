//! VariantsToTable over the local VariantWalkerBase and RuHTSJDK.
#![allow(non_snake_case)]
use crate::{
    base_utils::isTransition,
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal, run_cli, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantAttribute as Value, VariantContext, VariantContextError},
    vcf::{VCFHeader, VCFHeaderLineCount},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{
    ffi::OsStr,
    fmt::{Display, Write as _},
    fs::File,
    io::{BufWriter, Write},
    process::ExitCode,
};

const MISSING_DATA: &str = "NA";
const SPLIT_MULTI_ALLELIC_LONG_NAME: &str = "split-multi-allelic";
const SPLIT_MULTI_ALLELIC_SHORT_NAME: &str = "SMA";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("fields", "F", false, true),
    Spec::new("genotype-fields", "GF", false, true),
    Spec::new("asFieldsToTake", "ASF", false, true),
    Spec::new("asGenotypeFieldsToTake", "ASGF", false, true),
    Spec::new("show-filtered", "raw", true, false),
    Spec::new(SPLIT_MULTI_ALLELIC_LONG_NAME, SPLIT_MULTI_ALLELIC_SHORT_NAME, true, false),
    Spec::new("moltenize", "moltenize", true, false),
    Spec::new("error-if-missing-data", "EMD", true, false),
];

fn warn(message: &str) {
    if warnEnabled() { eprintln!("WARN  VariantsToTable - {message}"); }
}

fn decode(error: VariantContextError) -> crate::failure::Failure {
    exception(error.className(), &error)
}

// The default tabular mode needs only one buffer per output row. Molten
// output must retain cell boundaries until all missing fields have been checked.
struct Record {
    text: String,
    used: usize,
    cells: Option<Vec<String>>,
}

impl Record {
    fn new(molten: bool) -> Self {
        Self { text: String::new(), used: 0, cells: molten.then(Vec::new) }
    }

    fn clear(&mut self) {
        self.text.clear();
        self.used = 0;
    }

    fn next(&mut self) -> &mut String {
        let i = self.used;
        self.used += 1;
        if let Some(cells) = self.cells.as_mut() {
            // Reuse the cell buffers between sites, including after a shorter row.
            if i == cells.len() { cells.push(String::new()); }
            cells[i].clear();
            return &mut cells[i];
        }
        if i != 0 { self.text.push('\t'); }
        &mut self.text
    }
}

fn scalar(records: &mut [Record], value: impl Display) {
    for record in records {
        write!(record.next(), "{value}").unwrap();
    }
}

fn text(records: &mut [Record], value: &str) {
    for record in records {
        record.next().push_str(value);
    }
}

fn joined<T: Display>(s: &mut String, values: &[T]) {
    for (i, x) in values.iter().enumerate() {
        if i > 0 { s.push(','); }
        write!(s, "{x}").unwrap();
    }
}

fn addList<T: Display>(records: &mut [Record], values: &[T]) {
    if records.len() != 1 && records.len() == values.len() {
        for (record, value) in records.iter_mut().zip(values) {
            write!(record.next(), "{value}").unwrap();
        }
    } else {
        for record in records { joined(record.next(), values); }
    }
}

fn prettyPrintObject(s: &mut String, value: &Value) {
    match value {
        Value::Null => {}
        Value::List(items) => {
            for (i, x) in items.iter().enumerate() {
                if i > 0 { s.push(','); }
                prettyPrintObject(s, x);
            }
        }
        Value::Alleles(a) => joined(s, a),
        Value::Integers(a) => joined(s, a),
        Value::Doubles(a) => {
            for (i, v) in a.iter().enumerate() {
                if i > 0 { s.push(','); }
                s.push_str(&double::toString(*v));
            }
        }
        Value::String(v) => s.push_str(v),
        other => write!(s, "{other}").unwrap(),
    }
}

fn addFieldValue(records: &mut [Record], value: &Value) {
    if let Value::List(items) = value {
        if records.len() != 1 && records.len() == items.len() {
            addList(records, items);
            return;
        }
    }
    for record in records { prettyPrintObject(record.next(), value); }
}

fn addAlleleSpecificFieldValue(
    records: &mut [Record],
    text: &str,
    count: Option<VCFHeaderLineCount>,
    info: bool,
) -> HtsResult<()> {
    let kind = count.ok_or_else(|| {
        let line = if info { "VCFInfoHeaderLine" } else { "VCFFormatHeaderLine" };
        let method = if info { "getInfoHeaderLine" } else { "getFormatHeaderLine" };
        exception("java.lang.NullPointerException", format!(
            "Cannot invoke \"htsjdk.variant.vcf.{line}.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.{method}(String)\" is null"
        ))
    })?;
    let mut parts: Vec<_> = text.split(',').collect();
    if !text.is_empty() {
        while parts.last() == Some(&"") { parts.pop(); }
    }
    let first = usize::from(kind == VCFHeaderLineCount::R);
    if first > parts.len() {
        return Err(exception("java.lang.IllegalArgumentException", "fromIndex(1) > toIndex(0)"));
    }
    addList(records, &parts[first..]);
    Ok(())
}

fn handleMissingData(
    error: bool,
    field: &str,
    records: &mut [Record],
    vc: &VariantContext,
) -> HtsResult<()> {
    if error {
        return Err(user(format!("Missing field {field} in vc {} at {}",
            vc.getSource().unwrap_or("null"), vc.toString().map_err(decode)?)));
    }
    text(records, MISSING_DATA);
    Ok(())
}

fn utf16order(a: &String, b: &String) -> std::cmp::Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

fn site(
    vc: &VariantContext,
    field: &str,
    records: &mut [Record],
    split: bool,
    error: bool,
    lastQual: &mut Option<(u64, String)>,
) -> HtsResult<()> {
    let info = vc.getCommonInfo();
    match field {
        "CHROM" => text(records, vc.getContig()),
        "POS" => scalar(records, vc.getStart()),
        "REF" => {
            let reference = vc.getReference();
            match std::str::from_utf8(reference.getDisplayBases()) {
                Ok(bases) => text(records, bases),
                Err(_) => text(records, &reference.getDisplayString()),
            }
        }
        "ALT" => {
            let alleles = vc.getAlternateAlleles();
            if alleles.is_empty() && !split {
                text(records, ".");
            } else {
                addList(records, alleles);
            }
        }
        "EVENTLENGTH" => {
            let mut maxLength = 0i32;
            for a in vc.getAlternateAlleles() {
                let length = a.length() - vc.getReference().length();
                if length.abs() > maxLength.abs() { maxLength = length; }
            }
            scalar(records, maxLength);
        }
        "QUAL" => {
            // Long runs of reference records have identical missing QUAL.
            // Compare bits so the JDK spelling of -0.0 survives a cache hit.
            let value = info.getPhredScaledQual();
            let bits = value.to_bits();
            if lastQual.as_ref().is_none_or(|(key, _)| *key != bits) {
                *lastQual = Some((bits, double::toString(value)));
            }
            text(records, &lastQual.as_ref().unwrap().1);
        }
        "TRANSITION" => {
            let result = if vc.isSNP() && vc.isBiallelic() {
                i32::from(isTransition(vc.getReference().getBases()[0], vc.getAlternateAlleles()[0].getBases()[0]))
            } else { -1 };
            scalar(records, result);
        }
        "FILTER" if !info.isFiltered() => text(records, "PASS"),
        "FILTER" => scalar(records, vc.filtersInIterationOrder().join(",")),
        "ID" => text(records, vc.getID()),
        "HET" => scalar(records, vc.getHetCount().map_err(decode)?),
        "HOM-REF" => scalar(records, vc.getHomRefCount().map_err(decode)?),
        "HOM-VAR" => scalar(records, vc.getHomVarCount().map_err(decode)?),
        "NO-CALL" => scalar(records, vc.getNoCallCount().map_err(decode)?),
        "TYPE" => scalar(records, vc.getType()),
        "VAR" => scalar(records, vc.getHetCount().map_err(decode)? + vc.getHomVarCount().map_err(decode)?),
        "NSAMPLES" => scalar(records, vc.getNSamples()),
        "NCALLED" => scalar(records, vc.getNSamples() - vc.getNoCallCount().map_err(decode)?),
        "MULTI-ALLELIC" => scalar(records, vc.getAlternateAlleles().len() > 1),
        "SAMPLE_NAME" => {
            let sample = vc.getGenotypeByIndex(0).map_err(decode)?.ok_or_else(|| exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getSampleName()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotype(int)\" is null",
            ))?;
            text(records, sample.getSampleName().unwrap_or_default());
        }
        _ => {
            if let Some(value) = info.getAttribute(field) {
                addFieldValue(records, value);
            } else if let Some(prefix) = field.strip_suffix('*') {
                let mut values = info.getAttributes().iter()
                    .filter(|(k, _)| k.starts_with(prefix)).map(|(_, v)| v.to_string()).collect::<Vec<_>>();
                values.sort_unstable_by(utf16order);
                values.dedup();
                if values.is_empty() { text(records, MISSING_DATA); }
                else { scalar(records, values.join(",")); }
            } else {
                handleMissingData(error, field, records, vc)?;
            }
        }
    }
    Ok(())
}

struct SampleColumn {
    name: String,
    offset: Option<usize>,
    display: Option<String>,
}

impl SampleColumn {
    fn label(&self) -> &str { self.display.as_deref().unwrap_or(&self.name) }
}

struct VariantsToTable {
    fieldsToTake: Vec<String>,
    asFieldsToTake: Vec<(String, Option<VCFHeaderLineCount>)>,
    genotypeFieldsToTake: Vec<String>,
    asGenotypeFieldsToTake: Vec<(String, Option<VCFHeaderLineCount>)>,
    samples: Vec<SampleColumn>,
    splitMultiAllelic: bool,
    moltenizeOutput: bool,
    errorIfMissingData: bool,
    showFiltered: bool,
    nRecords: i64,
    records: Vec<Record>,
    lastQual: Option<(u64, String)>,
}

impl VariantsToTable {
    fn onTraversalStart(
        args: &ParsedArguments<'_>,
        header: &VCFHeader,
        out: &mut impl Write,
    ) -> HtsResult<Self> {
        let mut fields = args.values("fields").to_vec();
        let mut genotype = args.values("genotype-fields").to_vec();
        let specific = args.values("asFieldsToTake").to_vec();
        let mut specificGenotype = args.values("asGenotypeFieldsToTake").to_vec();
        if fields.is_empty() && genotype.is_empty() && specific.is_empty() && specificGenotype.is_empty() {
            warn("No fields were specified. All fields declared in the VCF header will be included in the output table.");
            fields.extend(["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"].map(str::to_owned));
            fields.extend(header.getInfoHeaderLines().into_iter().map(|l| l.getID().to_owned()));
            for line in header.getFormatHeaderLines() {
                let id = line.getID().to_owned();
                if id == "GT" { genotype.insert(0, id); } else { genotype.push(id); }
            }
        }
        let mut samples: &[String] = &[];
        if !genotype.is_empty() || !specificGenotype.is_empty() {
            samples = crate::vcf_utils_native::getSortedSampleSetForHeader(header);
            if samples.is_empty() {
                genotype.clear();
                specificGenotype.clear();
                warn("There are no samples - the genotype fields will be ignored");
                if fields.is_empty() && specific.is_empty() {
                    return Err(user("There are no samples and no fields - no output will be produced"));
                }
            }
        }
        let split = enabled(args, SPLIT_MULTI_ALLELIC_LONG_NAME, false);
        if specificGenotype.is_empty() && specific.is_empty() && !split {
            warn("Allele-specific fields will only be split if splitting multi-allelic variants is specified (`--split-multi-allelic` or `-SMA`");
        }
        let molten = enabled(args, "moltenize", false);
        let offsets = header.getSampleNameToOffset();
        let samples: Vec<_> = samples.iter().map(|name| SampleColumn {
            offset: offsets.and_then(|index| index.get(name)).and_then(|&i| usize::try_from(i).ok()),
            name: name.clone(),
            display: name.contains(' ').then(|| name.replace(' ', "_")),
        }).collect();
        if molten {
            writeln!(out, "RecordID\tSample\tVariable\tValue").map_err(internal)?;
        } else {
            let mut labels = fields.clone();
            labels.extend(specific.iter().cloned());
            for sample in &samples {
                let prefix = sample.label();
                for gf in genotype.iter().chain(&specificGenotype) {
                    labels.push(format!("{prefix}.{gf}"));
                }
            }
            writeln!(out, "{}", labels.join("\t")).map_err(internal)?;
        }
        // The header remains constant throughout this traversal. Resolve Number=A/R
        // once, preserving the original error only when a field is actually read.
        let asFieldsToTake = specific.into_iter().map(|key| {
            let count = header.getInfoHeaderLine(&key).map(|line| line.getCountType());
            (key, count)
        }).collect();
        let asGenotypeFieldsToTake = specificGenotype.into_iter().map(|key| {
            let count = header.getFormatHeaderLine(&key).map(|line| line.getCountType());
            (key, count)
        }).collect();
        Ok(Self {
            fieldsToTake: fields, asFieldsToTake,
            genotypeFieldsToTake: genotype, asGenotypeFieldsToTake, samples,
            splitMultiAllelic: split, moltenizeOutput: molten,
            errorIfMissingData: enabled(args, "error-if-missing-data", false),
            showFiltered: enabled(args, "show-filtered", false),
            nRecords: 0, records: Vec::new(), lastQual: None,
        })
    }

    fn apply(
        &mut self,
        vc: VariantContext,
        out: &mut impl Write,
    ) -> HtsResult<()> {
        if !self.showFiltered && vc.getCommonInfo().isFiltered() {
            return Ok(());
        }
        self.nRecords = self.nRecords.wrapping_add(1);
        let n = if self.splitMultiAllelic { vc.getAlternateAlleles().len() } else { 1 };
        while self.records.len() < n {
            self.records.push(Record::new(self.moltenizeOutput));
        }
        let records = &mut self.records[..n];
        for record in records.iter_mut() { record.clear(); }
        for field in &self.fieldsToTake {
            site(&vc, field, records, self.splitMultiAllelic, self.errorIfMissingData, &mut self.lastQual)?;
        }
        for (key, count) in &self.asFieldsToTake {
            if vc.getCommonInfo().hasAttribute(key) {
                let text = vc.getCommonInfo().getAttributeAsString(key, ".")
                    .unwrap_or_default().replace(['[', ']'], "");
                if self.splitMultiAllelic {
                    addAlleleSpecificFieldValue(records, &text, *count, true)?;
                } else {
                    scalar(records, text);
                }
            } else {
                handleMissingData(self.errorIfMissingData, key, records, &vc)?;
            }
        }
        // Resolve a lazy row only when a genotype field was requested. BCF and VCF
        // may expose different orders. Use the header offset only on a name match.
        let genotypes = if self.samples.is_empty() {
            &[][..]
        } else {
            vc.getGenotypes().getGenotypes().map_err(|e| decode(e.into()))?
        };
        for sample in &self.samples {
            let genotype = match sample.offset.and_then(|i| genotypes.get(i)) {
                Some(g) if g.getSampleName() == Some(sample.name.as_str()) => Some(g.as_ref()),
                _ => vc.getGenotype(sample.name.as_str()).map_err(decode)?.map(|g| g.as_ref()),
            };
            for field in &self.genotypeFieldsToTake {
                if genotype.is_some_and(|g| addGenotypeField(records, g, field)) {
                    continue;
                }
                handleMissingData(self.errorIfMissingData, field, records, &vc)?;
            }
            for (key, count) in &self.asGenotypeFieldsToTake {
                let Some(g) = genotype.filter(|g| g.hasAnyAttribute(key)) else {
                    handleMissingData(self.errorIfMissingData, key, records, &vc)?;
                    continue;
                };
                if key == "AD" {
                    let depths = g.getAD().expect("hasAD checked");
                    if self.splitMultiAllelic {
                        // Match addList: one pair per allele for equal widths.
                        // For other widths each record gets the full list of pairs.
                        if records.len() > 1 && depths.len() == records.len() + 1 {
                            for (r, alt) in records.iter_mut().zip(&depths[1..]) {
                                write!(r.next(), "{},{alt}", depths[0]).unwrap();
                            }
                        } else {
                            for record in records.iter_mut() {
                                let dst = record.next();
                                for (i, alt) in depths.iter().skip(1).enumerate() {
                                    if i != 0 { dst.push(','); }
                                    write!(dst, "{},{alt}", depths[0]).unwrap();
                                }
                            }
                        }
                    } else {
                        for r in records.iter_mut() { joined(r.next(), depths); }
                    }
                } else if self.splitMultiAllelic {
                    let raw = g.getExtendedAttribute(key).ok_or_else(|| exception(
                        "java.lang.NullPointerException",
                        "Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" is null"
                    ))?;
                    addAlleleSpecificFieldValue(records, &raw.to_string(), *count, false)?;
                } else {
                    let raw = g.getAnyAttribute(key).ok_or_else(|| exception(
                        "java.lang.NullPointerException",
                        "Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null"
                    ))?;
                    scalar(records, raw);
                }
            }
        }
        for record in records {
            if let Some(cells) = &record.cells {
                // Molten output reads the original columns sequentially and
                // deliberately omits labels for allele-specific fields.
                let mut cells = cells[..record.used].iter();
                for field in &self.fieldsToTake {
                    writeln!(out, "{}\tsite\t{}\t{}", self.nRecords, field, cells.next().unwrap()).map_err(internal)?;
                }
                for sample in &self.samples {
                    let label = sample.label();
                    for gf in &self.genotypeFieldsToTake {
                        writeln!(out, "{}\t{}\t{}\t{}", self.nRecords, label, gf, cells.next().unwrap()).map_err(internal)?;
                    }
                }
            } else {
                writeln!(out, "{}", record.text).map_err(internal)?;
            }
        }
        Ok(())
    }
}

// Borrow the two primary integer lists directly rather than constructing
// boxed Java-equivalent lists for each sample, each field and each alt.
fn addGenotypeField(records: &mut [Record], g: &Genotype, key: &str) -> bool {
    match key {
        "GT" if !g.isAvailable() => return false,
        "GT" => {
            // getGenotypeStringWithReferenceState(true) uses getBaseString(),
            // not display bases: a symbolic called allele has an empty string.
            let separator = if g.isPhased() {
                Genotype::PHASED_ALLELE_SEPARATOR
            } else {
                Genotype::UNPHASED_ALLELE_SEPARATOR
            };
            for record in records {
                let s = record.next();
                for (i, allele) in g.getAlleles().iter().enumerate() {
                    if i > 0 { s.push_str(separator); }
                    if allele.isNoCall() {
                        s.push('.');
                    } else if let Ok(bases) = std::str::from_utf8(allele.getBases()) {
                        s.push_str(bases);
                    } else {
                        s.push_str(&allele.getBaseString());
                    }
                }
            }
        }
        "AD" => {
            let Some(ad) = g.getAD() else { return false; };
            addList(records, ad);
        }
        "PL" => {
            let Some(pl) = g.getPL() else { return false; };
            addList(records, pl);
        }
        "GQ" if !g.hasGQ() => return false,
        "GQ" => scalar(records, g.getGQ()),
        "DP" if !g.hasDP() => return false,
        "DP" => scalar(records, g.getDP()),
        "FT" => match g.getFilters() {
            Some(filter) => text(records, filter),
            None => return false,
        },
        // One locked lookup instead of hasExtendedAttribute then get.
        _ => return g.withExtendedAttribute(key, |value| {
            if let Some(value) = value.filter(|v| !matches!(v, Value::Null)) {
                addFieldValue(records, value);
                true
            } else { false }
        }),
    }
    true
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut walker = VariantWalkerBase::new(args, &mut Vec::new())?;
    let path = args.get("output").expect("required output");
    // CouldNotCreateOutputFile(String, Exception) forwards the original
    // string as the complete user-facing message.
    let file = File::create(path).map_err(|_| user(path))?;
    let mut out = BufWriter::with_capacity(64 * 1024, file);
    let mut tool = VariantsToTable::onTraversalStart(args, walker.getHeaderForVariants(), &mut out)?;
    let status = walker.traverse(|vc| tool.apply(vc, &mut out));
    let flushed = out.flush().map_err(internal);
    let closed = walker.close();
    status?;
    flushed?;
    closed
}

pub(crate) fn run(args: &[String]) -> HtsResult<()> {
    if let Some(status) = crate::main_program::namedRequest("VariantsToTable", args) {
        return status;
    }
    crate::variant_walker_base_native::run_with_plugins(
        args, OPTIONS, |_| Ok(()), |parsed, ()| execute(parsed),
    )
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
