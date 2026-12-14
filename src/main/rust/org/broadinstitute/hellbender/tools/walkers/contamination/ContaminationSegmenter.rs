//! Segments of allelic copy-number state from the original pinned changepoint library interface.
#![allow(non_snake_case)]
use crate::{
    contamination_math::{self as api, BINDINGS},
    pileup_summary::PileupSummary,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};
use std::collections::HashMap;

const DETECTOR_SIG: &str = "([Ljava/lang/String;[I[I)Lhtsjdk/samtools/util/OverlapDetector;";

fn detector<'j>(env: &mut JNIEnv<'j>, sites: &[&PileupSummary]) -> HtsResult<JObject<'j>> {
    let names = api::strings(env, sites.iter().map(|s| s.getContig()))?;
    let positions = api::ints(env, &sites.iter().map(|s| s.getStart()).collect::<Vec<_>>())?;
    let index = api::ints(env, &(0..sites.len() as i32).collect::<Vec<_>>())?;
    Ok(env
        .call_static_method(
            BINDINGS,
            "detector",
            DETECTOR_SIG,
            &[(&names).into(), (&positions).into(), (&index).into()],
        )?
        .l()?)
}

pub(crate) fn subsetSites(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
    subsetLoci: &[&PileupSummary],
) -> HtsResult<Vec<usize>> {
    env.with_local_frame(16, |env| {
        let od = detector(env, subsetLoci)?;
        let names = api::strings(env, sites.iter().map(PileupSummary::getContig))?;
        let positions = api::ints(
            env,
            &sites
                .iter()
                .map(PileupSummary::getStart)
                .collect::<Vec<_>>(),
        )?;
        let found = env
            .call_static_method(
                BINDINGS,
                "overlapsAny",
                "(Lhtsjdk/samtools/util/OverlapDetector;[Ljava/lang/String;[I)[Z",
                &[(&od).into(), (&names).into(), (&positions).into()],
            )?
            .l()?;
        let found = jni::objects::JBooleanArray::from(found);
        let mut flags = vec![0; sites.len()];
        env.get_boolean_array_region(found, 0, &mut flags)?;
        Ok(flags
            .into_iter()
            .enumerate()
            .filter_map(|(i, v)| (v != 0).then_some(i))
            .collect())
    })
}

pub(crate) fn findSegments(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
) -> HtsResult<Vec<Vec<usize>>> {
    env.with_local_frame(32, |env| {
        let mut by_contig: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, site) in sites.iter().enumerate() {
            by_contig.entry(site.getContig()).or_default().push(i);
        }
        let names = api::strings(env, sites.iter().map(PileupSummary::getContig))?;
        let order = JObjectArray::from(
            env.call_static_method(
                BINDINGS,
                "keyOrder",
                "([Ljava/lang/String;)[Ljava/lang/String;",
                &[(&names).into()],
            )?
            .l()?,
        );
        let od = detector(env, &sites.iter().collect::<Vec<_>>())?;
        let mut segments = Vec::new();
        for i in 0..env.get_array_length(&order)? {
            env.with_local_frame(24, |env| -> HtsResult<()> {
                let name = JString::from(env.get_object_array_element(&order, i)?);
                let contig: String = env.get_string(&name)?.into();
                for (start, end) in findContigSegments(env, sites, &by_contig[contig.as_str()])? {
                    let raw = env
                        .call_static_method(
                            BINDINGS,
                            "overlaps",
                            "(Lhtsjdk/samtools/util/OverlapDetector;Ljava/lang/String;II)[I",
                            &[(&od).into(), (&name).into(), start.into(), end.into()],
                        )?
                        .l()?;
                    let mut values = api::read_ints(env, raw)?
                        .into_iter()
                        .map(|x| x as usize)
                        .collect::<Vec<_>>();
                    values.sort_by_key(|i| sites[*i].getStart());
                    segments.push(values);
                }
                Ok(())
            })?;
        }
        Ok(segments)
    })
}

fn findContigSegments(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
    contig: &[usize],
) -> HtsResult<Vec<(i32, i32)>> {
    let hets = contig
        .iter()
        .copied()
        .filter(|&i| (0.1..=0.9).contains(&sites[i].getAltFraction()))
        .collect::<Vec<_>>();
    if hets.is_empty() {
        return Ok(Vec::new());
    }
    let values = hets
        .iter()
        .map(|&i| {
            let a = sites[i].getAltFraction();
            a.min(1.0 - a)
        })
        .collect::<Vec<_>>();
    let changes = crate::kernel_segmenter::findChangepoints(
        env,
        &values,
        10,
        kernel,
        100,
        &[50],
        1.,
        1.,
        true,
    )?;
    let mut prev = 0;
    let mut spans = Vec::new();
    for last in changes.into_iter().chain(std::iter::once(hets.len() - 1)) {
        let first = &sites[hets[prev]];
        let end = &sites[hets[last]];
        let span = SimpleInterval::new(Some(first.getContig()), first.getStart(), end.getEnd())
            .map_err(|e| Failure(3, e.to_string()))?;
        spans.push((span.getStart(), span.getEnd()));
        prev = last + 1;
    }
    Ok(spans)
}

fn kernel(env: &mut JNIEnv, left: &[f64], right: &[f64]) -> HtsResult<Vec<f64>> {
    let exponents = left
        .iter()
        .flat_map(|a| {
            right.iter().map(move |b| {
                let diff = a - b;
                -(diff * diff) / (2. * 0.025)
            })
        })
        .collect::<Vec<_>>();
    api::transform(env, "exponentials", &exponents)
}
