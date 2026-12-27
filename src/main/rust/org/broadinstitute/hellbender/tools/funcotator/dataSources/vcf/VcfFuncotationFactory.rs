//! Local VCF data sources. A source is queried once for the entire variant,
//! and its allele annotations are reused across transcripts.
use super::{
    metadata::FuncotationMetadata,
    table::{Format, TableFuncotation},
    unsupported, user,
    vcf_metadata::VcfFuncotationMetadata,
    HtsResult, VC,
};
use crate::{
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::trimAlleles, variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantAttribute as Value, VariantContextBuilder as Builder},
    vcf::{
        VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Kind, VCFInfoHeaderLine,
        VCFReader,
    },
};
use std::collections::{BTreeMap, HashMap, HashSet};
#[path = "../../../../utils/haplotype/Event/native.rs"]
mod event;
use event::Event;

pub(in crate::funcotate_segments) struct Config {
    pub name: String,
    pub version: String,
    pub file: String,
}

struct Layout {
    fields: Vec<String>,
    columns: HashMap<String, usize>,
    metadata: VcfFuncotationMetadata,
    initial: Vec<&'static str>,
    overrides: BTreeMap<String, String>,
    excluded: HashSet<String>,
}

pub(in crate::funcotate_segments) struct VcfFuncotationFactory {
    info: String,
    source: FeatureDataSource,
    layout: Layout,
    annotations: Vec<TableFuncotation>,
    format: Format,
}

fn createFinalFieldName(name: &str, raw: &str) -> String {
    format!("{name}_{raw}")
}

fn copyWithRename(line: &VCFInfoHeaderLine, name: &str) -> HtsResult<VCFInfoHeaderLine> {
    let key = createFinalFieldName(name, line.getID());
    if line.isFixedCount() {
        VCFInfoHeaderLine::new(
            &key,
            line.getCount().map_err(internal)?,
            line.getType(),
            line.getDescription(),
        )
        .map_err(internal)
    } else {
        VCFInfoHeaderLine::new(
            &key,
            line.getCountType(),
            line.getType(),
            line.getDescription(),
        )
        .map_err(internal)
    }
}

fn createFuncotationVcfInfoHeaderLines(
    header: &VCFHeader,
    name: &str,
) -> HtsResult<Vec<VCFInfoHeaderLine>> {
    let mut rows = header
        .getInfoHeaderLines()
        .into_iter()
        .map(|x| copyWithRename(x, name))
        .collect::<HtsResult<Vec<_>>>()?;
    rows.push(
        VCFInfoHeaderLine::new(
            &createFinalFieldName(name, "ID"),
            Count::A,
            Kind::String,
            "ID of the variant from the data source creating this annotation.",
        )
        .map_err(internal)?,
    );
    rows.push(
        VCFInfoHeaderLine::new(
            &createFinalFieldName(name, "FILTER"),
            1,
            Kind::String,
            "FILTER status of the variant from the data source creating this annotation.",
        )
        .map_err(internal)?,
    );
    Ok(rows)
}

impl Layout {
    fn populateSupportedFieldNamesFromVcfFile(
        header: &VCFHeader,
        name: &str,
        manual: &BTreeMap<String, String>,
        exclude: &HashSet<&str>,
    ) -> HtsResult<Self> {
        let metadata =
            VcfFuncotationMetadata::create(createFuncotationVcfInfoHeaderLines(header, name)?);
        let mut ids: Vec<_> = header
            .getInfoHeaderLines()
            .into_iter()
            .map(|x| x.getID())
            .collect();
        ids.sort_unstable();
        ids.extend(["ID", "FILTER"]);
        let mut fields = Vec::with_capacity(ids.len());
        let mut initial = Vec::with_capacity(ids.len());
        let mut columns = HashMap::with_capacity(ids.len());
        let mut overrides = BTreeMap::new();
        let mut excluded = HashSet::new();
        for key in ids {
            if columns.contains_key(key) {
                continue;
            }
            let id = createFinalFieldName(name, key);
            if let Some(replacement) = manual.get(&id) {
                overrides.insert(id.clone(), replacement.clone());
            }
            if exclude.contains(id.as_str()) {
                excluded.insert(id.clone());
            }
            let line = metadata
                .retrieveHeaderInfo(&id)
                .ok_or_else(|| internal("incomplete VCF metadata"))?;
            initial.push(if line.getType() == Kind::Flag {
                "false"
            } else {
                ""
            });
            columns.insert(key.to_owned(), fields.len());
            fields.push(id);
        }
        if fields.len() != metadata.retrieveAllHeaderInfo().len() {
            return Err(internal("inconsistent VCF metadata"));
        }
        Ok(Self {
            fields,
            columns,
            initial,
            metadata,
            overrides,
            excluded,
        })
    }

    fn populateAnnotationMap(&self, source: &VC, query: &VC, alt: usize) -> HtsResult<Vec<String>> {
        let mut values = self
            .initial
            .iter()
            .map(|&x| x.to_owned())
            .collect::<Vec<_>>();
        for (key, value) in source.getAttributes().iter() {
            let Some(&i) = self.columns.get(key.as_str()) else {
                return Err(unsupported("VCF track has an undeclared INFO field"));
            };
            values[i] = match value {
                Value::List(items) => {
                    let count = if source.isBiallelic() && query.isBiallelic() {
                        Count::UNBOUNDED
                    } else {
                        self.metadata
                            .retrieveHeaderInfo(&self.fields[i])
                            .ok_or_else(|| internal("missing VCF INFO metadata"))?
                            .getCountType()
                    };
                    determineValueStringFromMultiallelicAttributeList(alt, items, count)?
                }
                _ => value.to_string(),
            };
        }
        values[self.columns["ID"]] = source.getID().to_owned();
        values[self.columns["FILTER"]] = source.filtersInIterationOrder().join(";");
        Ok(values)
    }
}

fn determineValueStringFromMultiallelicAttributeList(
    alt: usize,
    values: &[Value],
    count: Count,
) -> HtsResult<String> {
    let at = |i: usize| {
        values
            .get(i)
            .ok_or_else(|| unsupported("ALT allele outside INFO vector"))
    };
    match count {
        Count::A => Ok(at(alt)?.to_string()),
        Count::R => Ok(format!("{},{}", at(0)?, at(alt + 1)?)),
        _ => Ok(values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")),
    }
}

fn mergeDuplicateFuncotationFactoryVariant(existing: &mut Vec<String>, annotation: Vec<String>) {
    for (before, next) in existing.iter_mut().zip(annotation) {
        before.push('|');
        before.push_str(&next);
    }
}

fn simpleSplitIntoBiallelics(variant: &VC) -> HtsResult<Vec<Event>> {
    if variant.isBiallelic()
        && (variant.getReference().length() == 1
            || variant.getAlternateAlleles()[0].length() == 1
                && !variant.getAlternateAlleles()[0].isSymbolic())
    {
        return Ok(vec![Event::ofWithoutAttributes(variant)?]);
    }
    variant
        .getAlternateAlleles()
        .iter()
        .map(|alt| {
            let single = Builder::withLocation(
                "SimpleSplit",
                variant.getContig(),
                i64::from(variant.getStart()),
                i64::from(variant.getEnd()),
                vec![variant.getReference().clone(), alt.clone()],
            )
            .makeOwned()
            .map_err(internal)?;
            Event::ofWithoutAttributes(&trimAlleles(single, true, true)?)
        })
        .collect()
}

fn matchAllelesAndStart(query: &[Event], feature: &[Event]) -> Vec<Option<usize>> {
    query
        .iter()
        .map(|a| feature.iter().position(|b| b == a))
        .collect()
}

impl VcfFuncotationFactory {
    pub(in crate::funcotate_segments) fn new(
        config: Config,
        overrides: &BTreeMap<String, String>,
        excluded: &HashSet<&str>,
        format: Format,
    ) -> HtsResult<Self> {
        let source = FeatureDataSource::new(&config.file, None)?;
        let layout = Layout::populateSupportedFieldNamesFromVcfFile(
            source.reader.getFileHeader(),
            &config.name,
            overrides,
            excluded,
        )?;
        Ok(Self {
            info: format!("{} {}", config.name, config.version),
            source,
            layout,
            annotations: Vec::new(),
            format,
        })
    }
    pub(in crate::funcotate_segments) fn getInfoString(&self) -> &str {
        &self.info
    }
    pub(in crate::funcotate_segments) fn getSupportedFuncotationFields(&self) -> &[String] {
        &self.layout.fields
    }

    pub(in crate::funcotate_segments) fn createFuncotationsOnVariant(
        &mut self,
        variant: &VC,
        lookahead: i32,
    ) -> HtsResult<()> {
        self.annotations.clear();
        let mut hits: Vec<Option<Vec<String>>> = vec![None; variant.getAlternateAlleles().len()];
        let mut targets = None;
        let l = &self.layout;
        let mut compatible = false;
        for source in self.source.getValues(
            variant.getContig(),
            variant.getStart(),
            variant.getEnd(),
            lookahead,
        )? {
            compatible = true;
            if targets.is_none() {
                targets = Some(simpleSplitIntoBiallelics(variant)?);
            }
            let events = simpleSplitIntoBiallelics(source)?;
            let matches = matchAllelesAndStart(targets.as_deref().unwrap_or_default(), &events);
            for (slot, matched) in hits.iter_mut().zip(matches) {
                if let Some(alt) = matched {
                    let values = l.populateAnnotationMap(source, variant, alt)?;
                    match slot {
                        None => *slot = Some(values),
                        Some(previous) => mergeDuplicateFuncotationFactoryVariant(previous, values),
                    }
                }
            }
        }
        let empty = BTreeMap::new();
        let overrides = if compatible { &l.overrides } else { &empty };
        let excluded: HashSet<&str> = l.excluded.iter().map(String::as_str).collect();
        for hit in hits {
            let values = hit
                .as_ref()
                .map(|v| v.iter().map(String::as_str).collect::<Vec<_>>());
            let row = values.as_deref().unwrap_or(&l.initial);
            self.annotations.push(TableFuncotation::create(
                &l.fields,
                row,
                overrides,
                &excluded,
                self.format,
            ));
        }
        Ok(())
    }
    pub(in crate::funcotate_segments) fn annotation(&self, alt: usize) -> &TableFuncotation {
        &self.annotations[alt]
    }
    pub(in crate::funcotate_segments) fn close(&mut self) -> HtsResult<()> {
        self.source.reader.close().map_err(user)
    }
}
