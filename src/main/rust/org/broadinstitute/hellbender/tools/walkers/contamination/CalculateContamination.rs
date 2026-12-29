//! CalculateContamination.java, native local pileup-summary input and report output.
#![allow(non_snake_case)]
use crate::{
    contamination_model_native::ContaminationModel,
    contamination_record_native as ContaminationRecord,
    failure::{Failure, HtsResult},
    minor_allele_fraction_record_native as MinorAlleleFractionRecord,
    pileup_summary_native::PileupSummary,
    queryname_sam::run_cli,
};
use commons_math::inference::{Mean, Percentile};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const LOW: &str = "low-coverage-ratio-threshold";
const HIGH: &str = "high-coverage-ratio-threshold";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    Spec::new("matched-normal", "matched", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("tumor-segmentation", "segments", false, false),
    Spec::new(LOW, "", false, false),
    Spec::new(HIGH, "", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn filterSitesByCoverage(mut sites: Vec<PileupSummary>) -> Vec<PileupSummary> {
    sites.retain(|site| site.getTotalCount() > 10);
    let mut coverage: Vec<f64> = sites.iter().map(|site| f64::from(site.getTotalCount())).collect();
    let high = Mean::evaluate(&coverage) * 3.0;
    coverage.sort_unstable_by(f64::total_cmp);
    let low = Percentile::new(50.).unwrap().evaluate_sorted(&coverage) * 0.5;
    sites.retain(|site| {
        let depth = f64::from(site.getTotalCount());
        depth > low && depth < high
    });
    sites
}

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    // Barclay parses both options, but javac inlined the final primitive
    // fields in GATK 4.7.0.0 (filterSitesByCoverage offsets 78 and 86).
    for name in [LOW, HIGH] {
        if let Some(v) = args.get(name) {
            double::parseDouble(&JStr::from(v)).map_err(|_| Failure(1, format!(
                "Argument {name} has a bad value: {v}. Failure constructing 'Double' from the string '{v}'.")))?;
        }
    }
    let (sample, tumor) = PileupSummary::readWithSample(Path::new(args.get("input").unwrap()))?;
    let sites = filterSitesByCoverage(tumor);
    let matched = args.get("matched-normal")
        .map(|name| PileupSummary::readFromFile(Path::new(name)))
        .transpose()?.map(filterSitesByCoverage);
    let model = ContaminationModel::new(matched.as_deref().unwrap_or(&sites))?;
    if let Some(name) = args.get("tumor-segmentation") {
        let tumorModel;
        let source = if matched.is_some() {
            tumorModel = ContaminationModel::new(&sites)?;
            &tumorModel
        } else {
            &model
        };
        MinorAlleleFractionRecord::writeToFile(
            sample.as_deref(), source.segmentationRecords(), Path::new(name),
        )?;
    }
    let estimate = model.calculateContaminationFromHoms(&sites)?;
    ContaminationRecord::writeToFile(sample.as_deref(), estimate, Path::new(args.get("output").unwrap()))?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, doWork)
}
