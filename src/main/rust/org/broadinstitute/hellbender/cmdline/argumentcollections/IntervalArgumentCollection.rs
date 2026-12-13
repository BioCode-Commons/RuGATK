//! Interval selection used by GATKTool.initializeIntervals.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use crate::{
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::{coveredSize, createSetFromSequenceDictionary, subtractRegions},
    interval_utils::loadIntervals,
};
use jni::{objects::JObject, JNIEnv};
#[derive(Default)]
pub(crate) struct IntervalArgumentCollection {
    traversalParameters: std::cell::OnceCell<(Vec<GenomeLoc>, bool)>,
    pub intervalStrings: Vec<String>,
    pub excludeIntervalStrings: Vec<String>,
    pub intervalSetRule: Option<crate::interval_set_rule::IntervalSetRule>,
    pub intervalMergingRule: Option<crate::interval_merging_rule::IntervalMergingRule>,
    pub intervalPadding: Option<i32>,
    pub intervalExclusionPadding: Option<i32>,
}
impl IntervalArgumentCollection {
    pub fn intervalsSpecified(&self) -> bool {
        !self.intervalStrings.is_empty() || !self.excludeIntervalStrings.is_empty()
    }
    pub fn getTraversalParameters(
        &self,
        env: &mut JNIEnv,
        dict: &JObject,
    ) -> HtsResult<&(Vec<GenomeLoc>, bool)> {
        if !self.intervalsSpecified() {
            return Err(Failure(3, "No intervals specified".into()));
        }
        if self.traversalParameters.get().is_none() {
            let value = self.parseIntervals(env, dict)?;
            let _ = self.traversalParameters.set(value);
        }
        Ok(self
            .traversalParameters
            .get()
            .expect("initialized traversal parameters"))
    }
    fn parseIntervals(
        &self,
        env: &mut JNIEnv,
        dict: &JObject,
    ) -> HtsResult<(Vec<GenomeLoc>, bool)> {
        let merge = self.intervalMergingRule.unwrap_or_default()
            == crate::interval_merging_rule::IntervalMergingRule::ALL;
        let mut incl = if self.intervalStrings.is_empty() {
            createSetFromSequenceDictionary(env, dict)?
        } else {
            loadIntervals(
                env,
                &self.intervalStrings,
                dict,
                self.intervalSetRule.unwrap_or_default()
                    == crate::interval_set_rule::IntervalSetRule::INTERSECTION,
                merge,
                self.intervalPadding.unwrap_or(0),
            ).map_err(|e| if e.0==1 && e.1=="The specified intervals had an empty intersection" {
                Failure(1,format!("Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection", self.intervalStrings.join(", ")))
            } else { e })?
        };
        let excl = loadIntervals(
            env,
            &self.excludeIntervalStrings,
            dict,
            false,
            merge,
            self.intervalExclusionPadding.unwrap_or(0),
        )?;
        if excl.contains(&GenomeLoc::UNMAPPED) {
            return Err(Failure(2, "-XL unmapped is not currently supported".into()));
        }
        if !excl.is_empty() {
            let before = coveredSize(&incl);
            incl = subtractRegions(incl, &excl);
            if incl.is_empty() {
                return Err(Failure(
                    1,
                    format!("Argument -L,-XL has a bad value: [{}], [{}]. The intervals specified for exclusion with -XL removed all territory specified by -L.",self.intervalStrings.join(", "),self.excludeIntervalStrings.join(", ")),
                ));
            }
            eprintln!(
                "Initial include intervals span {before} loci; exclude intervals span {} loci",
                coveredSize(&excl)
            );
            let removed = before - coveredSize(&incl);
            let percent = (removed as f64) / (0.01 * (before as f64));
            let a = env
                .call_static_method(
                    "java/lang/Long",
                    "valueOf",
                    "(J)Ljava/lang/Long;",
                    &[removed.into()],
                )?
                .l()?;
            let b = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[percent.into()],
                )?
                .l()?;
            let fields = env.new_object_array(2, "java/lang/Object", &a)?;
            env.set_object_array_element(&fields, 1, &b)?;
            let template =
                env.new_string("Excluding %d loci from original intervals (%.2f%% reduction)")?;
            let line = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&template).into(), (&fields).into()],
                )?
                .l()?;
            eprintln!("{}", crate::reference_types::text(env, &line, "toString")?);
        }
        eprintln!("Processing {} bp from intervals", coveredSize(&incl));
        let unmapped = incl.last() == Some(&GenomeLoc::UNMAPPED);
        if unmapped {
            incl.pop();
        }
        Ok((incl, unmapped))
    }
}
