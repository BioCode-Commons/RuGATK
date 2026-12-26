//! Mutually exclusive stratification followed by independent cluster engines.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    reference_context_native::ReferenceContext,
    stratified_clustering_table_parser::tableParser,
    sv_call_record::{ActiveCall as Call, SVCallRecord},
    sv_call_record_utils::{argument, state},
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Params,
    sv_cluster_engine::SVClusterEngine,
    sv_cluster_engine_factory::createCanonical,
    sv_cluster_walker::{run_cluster, Settings},
    sv_stratification_arguments::SVStratificationEngineArgumentsCollection as Limits,
    sv_stratification_engine::{gatk, SVStratificationEngine},
    sv_stratify::{loadStratificationConfig, DEFAULT_STRATUM},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary as Dict,
    variant::variantcontext::{VariantAttribute as Value, VariantContextBuilder as Builder},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const CONFIG: &str = "clustering-config";
pub(crate) struct GroupedSVCluster {
    stratEngine: SVStratificationEngine,
    limits: Limits,
    engines: Vec<(String, SVClusterEngine)>,
}
impl GroupedSVCluster {
    pub(crate) fn onTraversalStart(
        args: &ParsedArguments,
        settings: &Settings,
        dict: &Dict,
    ) -> HtsResult<Self> {
        let limits = Limits::new(args)?;
        let stratEngine = loadStratificationConfig(args, dict)?;
        if stratEngine.getStrata().next().is_none() {
            return Err(state("No strata defined with --stratify-config"));
        }
        let config = tableParser(args.get(CONFIG).ok_or("Missing clustering configuration")?)?;
        let mut engines = Vec::with_capacity(config.len());
        for name in stratEngine.getStrata() {
            if let Some(&p) = config.get(name) {
                let algorithm = settings
                    .algorithm
                    .ok_or_else(|| argument("Unsupported algorithm: DEFRAGMENT_CNV"))?;
                let mut engine = createCanonical(
                    algorithm,
                    settings.collapser,
                    settings.enableCnv,
                    Params::uniform(p),
                );
                engine.group = Some(name.to_owned());
                engines.push((name.to_owned(), engine));
            }
        }
        if stratEngine.getStrata().count() != config.len() {
            return Err(state(
                "Stratification and clustering configurations have a different number of groups.",
            ));
        }
        for name in stratEngine.getStrata() {
            if !config.contains_key(name) {
                return Err(state(format!(
                    "Could not find group {name} in clustering configuration."
                )));
            }
        }
        let buckets = ((engines.len() * 4 + 2) / 3).max(16).next_power_of_two();
        engines.sort_by_key(|(name, _)| {
            let h = name
                .encode_utf16()
                .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(c.into()));
            ((h ^ (h >> 16)) as usize) & (buckets - 1)
        });
        Ok(Self {
            stratEngine,
            limits,
            engines,
        })
    }
    pub(crate) fn applyRecord(
        &mut self,
        record: std::rc::Rc<Call>,
        length: i32,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Vec<Call>> {
        let projected = SVCallRecord {
            contigA: record.site.getContig(),
            positionA: record.site.getStart(),
            contigB: std::borrow::Cow::Borrowed(record.contigB.as_str()),
            positionB: record.positionB,
            svType: record.svType,
            length: record.length,
        };
        let mut matches = Vec::new();
        self.stratEngine
            .getMatches(&projected, &self.limits, &mut matches)?;
        if matches.len() > 1 {
            return Err(gatk(format!("Record {} matched multiple groups: {}. Groups must be mutually exclusive. Please modify the group configurations and/or tracks so that no variant can match more than one group.",record.site.getID(),matches.join(", "))));
        }
        let Some(name) = matches.first().copied() else {
            let mut record = std::rc::Rc::unwrap_or_clone(record);
            let id = record.site.getID().to_owned();
            let mut builder = Builder::fromOwnedVariant(record.site);
            builder.attribute("MEMBERS", Value::List(vec![Value::String(id)]));
            builder.attribute("STRAT", Value::List(vec![Value::from(DEFAULT_STRATUM)]));
            record.site = builder.makeOwned().map_err(internal)?;
            return Ok(vec![record]);
        };
        let (_, engine) = self
            .engines
            .iter_mut()
            .find(|(n, _)| n == name)
            .ok_or_else(|| state(format!("Group undefined: {name}")))?;
        engine.addAndFlush(record, length, reference)
    }
    pub(crate) fn onTraversalSuccess(
        &mut self,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Vec<Call>> {
        let mut result = Vec::new();
        for (_, engine) in &mut self.engines {
            result.extend(engine.flush(reference)?);
        }
        Ok(result)
    }
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options = crate::required_sv_stratification_arguments::arguments();
    options.push(Spec::new(CONFIG, "", false, false).required().taggable());
    run_cluster(args, options, true)
}
