//! Read pileup summaries, infer genotypes and write contamination and optional segment tables.
#![allow(non_snake_case)]
use crate::{
    contamination_math,
    contamination_model::ContaminationModel,
    contamination_record::ContaminationRecord,
    minor_allele_fraction_record::MinorAlleleFractionRecord,
    pileup_summary::PileupSummary,
    reference_types::HtsResult,
};
use jni::{
    errors::{Error, Result},
    objects::JObject,
    JNIEnv,
};
use std::rc::Rc;

fn filterSitesByCoverage(
    env: &mut JNIEnv,
    allSites: Vec<PileupSummary>,
) -> HtsResult<Vec<PileupSummary>> {
    let covered = allSites
        .into_iter()
        .filter(|s| s.getTotalCount() > 10)
        .collect::<Vec<_>>();
    let coverage = covered
        .iter()
        .map(|s| f64::from(s.getTotalCount()))
        .collect::<Vec<_>>();
    let median = contamination_math::evaluate(
        env,
        "org/apache/commons/math3/stat/descriptive/rank/Median",
        None,
        &coverage,
    )?;
    let mean = contamination_math::evaluate(
        env,
        "org/apache/commons/math3/stat/descriptive/moment/Mean",
        None,
        &coverage,
    )?;
    // The release bytecode inlines both final primitive fields in filterSitesByCoverage.
    // Barclay still parses the corresponding arguments on the original command class.
    let lo = median * 0.5;
    let hi = mean * 3.0;
    Ok(covered
        .into_iter()
        .filter(|s| {
            let n = f64::from(s.getTotalCount());
            n > lo && n < hi
        })
        .collect())
}
fn argument<'j>(env:&mut JNIEnv<'j>, tool:&JObject, name:&str)->HtsResult<JObject<'j>> {
    // getfield in the original class resolves the declaring field even when a subclass shadows it.
    const OWNER:&str="org/broadinstitute/hellbender/tools/walkers/contamination/CalculateContamination";
    let field=env.get_field_id(OWNER,name,"Ljava/io/File;")?;
    Ok(env.get_field_unchecked(tool,field,jni::signature::ReturnType::Object)?.l()?)
}

pub fn doWork<'j>(env: &mut JNIEnv<'j>, tool: &JObject) -> Result<JObject<'j>> {
    let mut line = 116;
    let result = (|| -> HtsResult<()> {
        let input = argument(env,tool,"inputPileupSummariesTable")?;
        let (sample, allSites) = PileupSummary::readFromFileObject(env, &input)?;
        line = 118;
        let sites = Rc::new(filterSitesByCoverage(env, allSites)?);
        let matched = argument(env,tool,"matchedPileupSummariesTable")?;
        let genotypingSites = if matched.is_null() {
            sites.clone()
        } else {
            line = 122;
            let (_, normal) = PileupSummary::readFromFileObject(env, &matched)?;
            Rc::new(filterSitesByCoverage(env, normal)?)
        };
        line = 124;
        let model = ContaminationModel::new(env, genotypingSites)?;
        let outputSegments = argument(env,tool,"outputTumorSegmentation")?;
        if !outputSegments.is_null() {
            line = 127;
            let records = if matched.is_null() {
                model.segmentationRecords()?
            } else {
                ContaminationModel::new(env, sites.clone())?.segmentationRecords()?
            };
            line = 128;
            MinorAlleleFractionRecord::writeToFile(
                env,
                sample.as_deref(),
                &records,
                &outputSegments,
            )?;
        }
        line = 131;
        let (c, error) = model.calculateContaminationFromHoms(env, &sites)?;
        let output = argument(env,tool,"outputTable")?;
        line = 132;
        ContaminationRecord::writeToFile(
            env,
            &[ContaminationRecord::new(sample, c, error)],
            &output,
        )
    })();
    if let Err(failure) = result {
        if !env.exception_check()? {
            let trace = failure.2.as_deref().unwrap_or(&failure.1);
            let (header, frames) = trace.split_once("\n\tat ").unwrap_or((trace, ""));
            let (class, msg) = if let Some((kind, msg)) = header
                .split_once(": ")
                .filter(|(kind, _)| kind.starts_with("java.") || kind.starts_with("org."))
            {
                (kind.replace('.', "/"), msg)
            } else if failure.0 == 2 && header.starts_with("Bad input: ") {
                (
                    "org/broadinstitute/hellbender/exceptions/UserException$BadInput".into(),
                    header,
                )
            } else if failure.0 == 2 {
                (
                    "org/broadinstitute/hellbender/exceptions/UserException".into(),
                    header,
                )
            } else {
                ("java/lang/IllegalStateException".into(), header)
            };
            let msg = if class.ends_with("$BadInput") {
                msg.strip_prefix("Bad input: ").unwrap_or(msg)
            } else {
                msg
            };
            env.throw_new(class, msg)?;
            if !frames.is_empty() {
                let throwable = env.exception_occurred()?;
                env.exception_clear()?;
                let frames = env.new_string(frames)?;
                env.call_static_method(
                    contamination_math::BINDINGS,
                    "prependFrames",
                    "(Ljava/lang/Throwable;Ljava/lang/String;)V",
                    &[(&throwable).into(), (&frames).into()],
                )?;
                env.throw(throwable)?;
            }
        }
        const CLASS: &str =
            "org.broadinstitute.hellbender.tools.walkers.contamination.CalculateContamination";
        crate::annotation_trace::restore(
            env,
            CLASS,
            "doWork",
            "calculateContamination",
            false,
            |_| {
                vec![crate::java_stack_trace::Site::new(
                    CLASS,
                    "doWork",
                    "CalculateContamination.java",
                    line,
                )]
            },
        );
        return Err(Error::JavaException);
    }
    env.call_method(
        env.new_string("SUCCESS")?,
        "intern",
        "()Ljava/lang/String;",
        &[],
    )?
    .l()
}
