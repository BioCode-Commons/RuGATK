//! VCF renderer for segments, using the same writer and index as the walkers.
use super::{
    converter::Segment,
    engine::GENCODE_FIELDS,
    options::*,
    render::{ordered_keys, META_FIELDS, SOURCE_FIELDS},
    simple::Annotations,
    HtsResult, ParsedArguments, ReferenceContext,
};
use crate::variant_walker_base_native::{internal, writerError, VariantWalkerBase};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, Allele, VariantContextBuilder},
    vcf::{
        VCFHeader, VCFHeaderLine, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine,
        VCFMetadataLine,
    },
};
use std::fmt::Write;
fn sanitize(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for c in value.chars() {
        if matches!(c, ',' | ';' | '=' | '\t' | '|' | ' ' | '\n' | '#') {
            write!(out, "_%{:02X}_", c as u32).unwrap();
        } else {
            out.push(c);
        }
    }
    out
}
pub(super) struct VcfOutputRenderer {
    writer: Box<dyn VariantContextWriter>,
    source_columns: Vec<usize>,
    metadata_columns: Vec<usize>,
    manual: Option<String>,
}
impl VcfOutputRenderer {
    pub fn new(
        args: &ParsedArguments<'_>,
        path: &str,
        mut lines: Vec<VCFMetadataLine>,
        source: &str,
        exclude: &[&str],
        a: Annotations,
        reference: &ReferenceContext,
    ) -> HtsResult<Self> {
        let mut dictionary = Some(reference.getSequenceDictionary()?.clone());
        let mut writer =
            VariantWalkerBase::createVCFWriterWithDictionary(args, &mut dictionary, path)?;
        let mut names: Vec<_> = GENCODE_FIELDS
            .iter()
            .map(|field| format!("{}{field}", a.gencode))
            .collect();
        let mut extra: Vec<&str> = Vec::new();
        for key in ordered_keys(args, ANNOTATION_DEFAULTS_LONG_NAME)
            .chain(ordered_keys(args, ANNOTATION_OVERRIDES_LONG_NAME))
        {
            if !extra.contains(&key)
                && (a.defaults.contains_key(key) || a.overrides.contains_key(key))
            {
                extra.push(key);
                names.push(key.to_owned());
            }
        }
        names.retain(|k| !exclude.contains(&k.as_str()));
        let manual = (!extra.is_empty()).then(|| {
            extra
                .into_iter()
                .filter(|k| !exclude.contains(k))
                .filter_map(|k| a.overrides.get(k).or_else(|| a.defaults.get(k)))
                .map(|s| sanitize(s))
                .collect::<Vec<_>>()
                .join("|")
        });
        let source_columns = (0..SOURCE_FIELDS.len())
            .filter(|&i| names.contains(&format!("{}{}", a.gencode, SOURCE_FIELDS[i])))
            .collect();
        let metadata_columns = (0..META_FIELDS.len())
            .filter(|&i| names.iter().any(|k| k == META_FIELDS[i]))
            .map(|i| i + SOURCE_FIELDS.len())
            .collect();
        let version = format!("4.7.0.0 | {source}");
        lines.push(
            VCFHeaderLine::new(
                crate::funcotate_segments::shared::FUNCOTATOR_VERSION_VCF_HEADERLINE_KEY,
                version.as_str(),
            )
            .map_err(internal)?
            .into(),
        );
        let description = format!(
            "Functional annotation from the Funcotator tool.  Funcotation fields are: {}",
            names.join("|")
        );
        lines.push(
            VCFInfoHeaderLine::new(
                "FUNCOTATION",
                VCFHeaderLineCount::A,
                VCFHeaderLineType::String,
                description.as_str(),
            )
            .map_err(internal)?
            .into(),
        );
        let header = VCFHeader::fromMetaData(lines);
        writer.writeHeader(&header).map_err(internal)?;
        Ok(Self {
            writer,
            source_columns,
            metadata_columns,
            manual,
        })
    }
    pub fn write(&mut self, seg: &Segment<'_>, fields: &[&str; 12]) -> HtsResult<()> {
        let mut b = VariantContextBuilder::new();
        b.loc(
            seg.record.getContig(),
            i64::from(seg.record.getStart()),
            i64::from(seg.record.getEnd()),
        )
        .alleles(vec![
            Allele::createByte(seg.reference as u8, true).map_err(internal)?,
            Allele::createAlternate(seg.alternate).map_err(internal)?,
        ]);
        for (k, v) in &seg.fields {
            if k == "END" {
                b.attribute(k, seg.record.getEnd());
            } else {
                b.attribute(k, v.as_str());
            }
        }
        let mut result = String::from("[");
        // GATK joins the source and input metadata funcotations separately.
        // Both groups retain their delimiter when no member is in the header.
        for (group, columns) in [&self.source_columns, &self.metadata_columns]
            .iter()
            .enumerate()
        {
            if group != 0 {
                result.push('|');
            }
            for (i, &index) in columns.iter().enumerate() {
                if i != 0 {
                    result.push('|');
                }
                result.push_str(&sanitize(fields[index]));
            }
        }
        if let Some(extra) = &self.manual {
            result.push('|');
            result.push_str(extra);
        }
        result.push(']');
        // The input segment has its own INFO map. The renderer takes
        // a builder copy before inserting FUNCOTATION, which determines
        // the validation order for unregistered INFO keys.
        let segment = b.makeOwned().map_err(internal)?;
        let mut b = VariantContextBuilder::fromOwnedVariant(segment);
        b.attribute("FUNCOTATION", result);
        self.writer
            .add(b.makeOwned().map_err(internal)?)
            .map_err(writerError)
    }
    pub fn close(mut self) -> HtsResult<()> {
        self.writer.close().map_err(internal)
    }
}

pub(super) mod variants {
    use crate::{
        failure::HtsResult,
        filter_funcotations::funcotator_utils::variants::sanitizeFuncotationFieldForVcf,
        funcotate_segments::{
            engine::{self, GENCODE_FIELDS as FIELDS},
            options::{ANNOTATION_DEFAULTS_LONG_NAME, ANNOTATION_OVERRIDES_LONG_NAME},
            render::ordered_keys,
            variant::{
                args,
                factory::{DataSourceFuncotationFactory, Factory, Source},
                GencodeFuncotation, Site,
            },
        },
        variant_walker_base_native::{getDefaultToolVCFHeaderLines, internal},
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext as VC;
    use ruhtsjdk::htsjdk::variant::vcf::{
        VCFHeader, VCFHeaderLine, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine,
    };
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
    use std::collections::{BTreeMap, HashSet};
    pub(in crate::funcotate_segments) struct VcfOutputRenderer {
        keep: [bool; FIELDS.len()],
        pub(in crate::funcotate_segments) factory: DataSourceFuncotationFactory,
        manual: Option<String>,
        tables: Vec<Factory>,
        cosmic: Option<usize>,
        extra_fields: Vec<String>,
    }
    impl VcfOutputRenderer {
        pub fn new(
            arguments: &ParsedArguments<'_>,
            prefix: &str,
            mut defaults: BTreeMap<String, String>,
            mut overrides: BTreeMap<String, String>,
            sources: Vec<Source>,
        ) -> HtsResult<Self> {
            let exclude = arguments
                .values("exclude-field")
                .iter()
                .map(String::as_str)
                .collect::<HashSet<_>>();
            let factory =
                DataSourceFuncotationFactory::initializeAnnotationOverrides(prefix, &overrides);
            engine::getUnaccountedForAnnotations(&mut defaults, prefix);
            engine::getUnaccountedForAnnotations(&mut overrides, prefix);
            let mut tables = sources
                .into_iter()
                .map(|config| {
                    Factory::new(
                        config,
                        &overrides,
                        &exclude,
                        crate::funcotate_segments::variant::table::Format::Vcf,
                    )
                })
                .collect::<HtsResult<Vec<_>>>()?;
            tables.sort_by(|a, b| a.getInfoString().cmp(b.getInfoString()));
            let mut extra_fields = Vec::new();
            for table in &tables {
                for name in table.getSupportedFuncotationFields() {
                    overrides.remove(name);
                    defaults.remove(name);
                    if !exclude.contains(name.as_str()) {
                        extra_fields.push(name.clone());
                    }
                }
            }
            // LinkedHashMap.putAll replaces existing values without moving
            // the key to the end of the map. Render only unclaimed fields.
            let mut manual_values = Vec::new();
            for key in ordered_keys(arguments, ANNOTATION_DEFAULTS_LONG_NAME)
                .chain(ordered_keys(arguments, ANNOTATION_OVERRIDES_LONG_NAME))
            {
                if exclude.contains(key) || extra_fields.iter().any(|k| k == key) {
                    continue;
                }
                if let Some(value) = overrides.get(key).or_else(|| defaults.get(key)) {
                    extra_fields.push(key.to_owned());
                    manual_values.push(sanitizeFuncotationFieldForVcf(value));
                }
            }
            // An excluded manual funcotation still exists as a data source.
            let manual =
                (!defaults.is_empty() || !overrides.is_empty()).then(|| manual_values.join("|"));
            Ok(Self {
                cosmic: tables.iter().position(|t| matches!(t, Factory::Cosmic(_))),
                tables,
                keep: std::array::from_fn(|i| {
                    !exclude.contains(format!("{prefix}{}", FIELDS[i]).as_str())
                }),
                factory,
                manual,
                extra_fields,
            })
        }
        pub fn prepare(&mut self, vc: &VC, lookahead: i32) -> HtsResult<()> {
            for source in &mut self.tables {
                source.prepare(vc, lookahead)?;
            }
            Ok(())
        }
        pub fn close(&mut self) -> HtsResult<()> {
            for source in &mut self.tables {
                source.close()?;
            }
            Ok(())
        }
        pub fn addGencode(&mut self, tx: &GencodeFuncotation<'_>) {
            let Some(i) = self.cosmic else { return; };
            if let Factory::Cosmic(factory) = &mut self.tables[i] {
                factory.addGencode(tx);
            }
        }
        pub fn finishGencode(&mut self, vc: &VC) -> HtsResult<()> {
            let Some(i) = self.cosmic else { return Ok(()); };
            if let Factory::Cosmic(factory) = &mut self.tables[i] {
                factory.createFuncotationsOnVariant(vc)?;
            }
            Ok(())
        }
        pub fn appendTableAnnotations(
            &self,
            out: &mut String,
            transcript: &str,
            gene: &str,
            alt: usize,
            mut has_previous: bool,
        ) {
            for value in self
                .tables
                .iter()
                .map(|f| f.render(transcript, gene, alt))
                .chain(self.manual.as_deref())
            {
                if has_previous {
                    out.push('|');
                }
                out.push_str(value);
                has_previous = true;
            }
        }
        pub fn createVCFHeader(
            &self,
            arguments: &ParsedArguments<'_>,
            input: &VCFHeader,
            version: &str,
            mode: &str,
        ) -> HtsResult<VCFHeader> {
            let mut lines = input.getMetaDataInInputOrder();
            let fields = FIELDS
                .iter()
                .zip(self.keep)
                .filter_map(|(f, keep)| keep.then(|| format!("Gencode_{version}_{f}")))
                .chain(self.extra_fields.iter().cloned())
                .collect::<Vec<_>>()
                .join("|");
            getDefaultToolVCFHeaderLines(&mut lines, arguments, "Funcotator", args::OPTIONS)?;
            let mut provenance = format!("4.7.0.0 | Gencode {version} {mode}");
            for table in &self.tables {
                provenance.push_str(" | ");
                provenance.push_str(table.getInfoString());
            }
            lines.push(
                VCFHeaderLine::new(
                    crate::funcotate_segments::shared::FUNCOTATOR_VERSION_VCF_HEADERLINE_KEY,
                    provenance,
                )
                .map_err(internal)?
                .into(),
            );
            lines.push(VCFInfoHeaderLine::new("FUNCOTATION",VCFHeaderLineCount::A,VCFHeaderLineType::String,
                &format!("Functional annotation from the Funcotator tool.  Funcotation fields are: {fields}")).map_err(internal)?.into());
            VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
                .map_err(internal)
        }
        fn adjustIndelAlleleInformation<'a>(site: &Site<'a>) -> (i32, i32, &'a str, &'a str) {
            match site.kind {
                "INS" => (
                    site.start,
                    site.start + 1,
                    "-",
                    &site.alt[site.reference.len()..],
                ),
                "DEL" => (
                    site.start + 1,
                    site.start + site.reference.len() as i32 - 1,
                    &site.reference[site.alt.len()..],
                    "-",
                ),
                _ => (site.start, site.end, site.reference, site.alt),
            }
        }
        pub fn write(
            &self,
            site: &Site<'_>,
            item: &GencodeFuncotation<'_>,
            others: &str,
            compatible: bool,
            out: &mut String,
        ) {
            let (start, end, reference, alt) = Self::adjustIndelAlleleInformation(site);
            let (s, e) = (start.to_string(), end.to_string());
            let mut values = [
                item.gene(),
                site.assembly,
                site.chromosome,
                &s,
                &e,
                item.classification,
                item.secondary,
                site.kind,
                reference,
                reference,
                alt,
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
                if site.kind == "NA"
                    && item.tx.is_none()
                    && site.reference.len() > 1
                    && site.start > 10
                {
                    // Intergenic annotations use createReferenceSnippet rather
                    // than the transcript-specific symbolic allele route.
                    &site.context.as_str()[1..]
                } else {
                    site.context.as_str()
                },
                others,
            ];
            if compatible {
                self.factory.setOverrideValuesInFuncotations(&mut values);
            }
            let mut first = true;
            for (value, keep) in values.into_iter().zip(self.keep) {
                if keep {
                    if !first {
                        out.push('|')
                    }
                    first = false;
                    out.push_str(&sanitizeFuncotationFieldForVcf(value));
                }
            }
        }
    }
}
