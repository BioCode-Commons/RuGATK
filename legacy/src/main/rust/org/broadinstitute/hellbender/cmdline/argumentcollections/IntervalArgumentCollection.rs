//! Interval selection used by GATKTool.initializeIntervals.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use crate::{
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::{coveredSize, createSetFromSequenceDictionary, subtractRegions},
    interval_utils::loadIntervals,
};
use jni::{objects::JObject, JNIEnv};
pub(crate) const fn site(method: &'static str, line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.cmdline.argumentcollections.IntervalArgumentCollection",
        method, "IntervalArgumentCollection.java", line,
    )
}
fn frame(env: &mut JNIEnv, method: &'static str, line: i32, err: Failure) -> Failure {
    if err.0 != 3 {
        return err;
    }
    site(method, line).propagates(env, err)
}

pub(crate) trait IntervalString {
    fn as_interval_string(&self) -> Option<&str>;
}

impl IntervalString for String {
    fn as_interval_string(&self) -> Option<&str> {
        Some(self)
    }
}

impl IntervalString for Option<String> {
    fn as_interval_string(&self) -> Option<&str> {
        self.as_deref()
    }
}

#[derive(Default)]
pub(crate) struct IntervalArgumentCollection<S = String> {
    pub(crate) use_walker_logger: bool,
    pub(crate) traversalParameters: std::cell::OnceCell<(Vec<GenomeLoc>, bool)>,
    pub intervalStrings: Vec<S>,
    pub excludeIntervalStrings: Vec<String>,
    pub intervalSetRule: Option<crate::interval_set_rule::IntervalSetRule>,
    pub intervalMergingRule: Option<crate::interval_merging_rule::IntervalMergingRule>,
    pub intervalPadding: Option<i32>,
    pub intervalExclusionPadding: Option<i32>,
}
impl<S: IntervalString> IntervalArgumentCollection<S> {
    fn intervalStringsForMessage(&self) -> String {
        self.intervalStrings
            .iter()
            .map(|s| s.as_interval_string().unwrap_or("null"))
            .collect::<Vec<_>>()
            .join(", ")
    }

    pub fn intervalsSpecified(&self) -> bool {
        !self.intervalStrings.is_empty() || !self.excludeIntervalStrings.is_empty()
    }
    pub(crate) fn getIntervals(&self, env: &mut JNIEnv, dict: &JObject) -> HtsResult<&[GenomeLoc]> {
        self.getTraversalParameters(env, dict)
            .map(|p| p.0.as_slice())
            .map_err(|error| frame(env, "getIntervals", 111, error))
    }
    pub fn getTraversalParameters(
        &self,
        env: &mut JNIEnv,
        dict: &JObject,
    ) -> HtsResult<&(Vec<GenomeLoc>, bool)> {
        if !self.intervalsSpecified() {
            return Err(frame(env,"getTraversalParameters",176,Failure(3,concat!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Cannot call getTraversalParameters() ",
                "without specifying either intervals to include or exclude.").into())));
        }
        if self.traversalParameters.get().is_none() {
            let _caller = crate::java_stack_trace::CallerScope::enter(&[site("getTraversalParameters", 180)]);
            let value = self
                .parseIntervals(env, dict)
                .map_err(|e| frame(env, "getTraversalParameters", 180, e))?;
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
            let _caller = crate::java_stack_trace::CallerScope::enter(&[site("parseIntervals", 200)]);
            loadIntervals(
                env,
                &self.intervalStrings,
                dict,
                self.intervalSetRule.unwrap_or_default()
                    == crate::interval_set_rule::IntervalSetRule::INTERSECTION,
                merge,
                self.intervalPadding.unwrap_or(0),
            ).map_err(|e| if e.0==1 && e.1=="The specified intervals had an empty intersection" {
                Failure(1,format!("Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection", self.intervalStringsForMessage()))
            } else { frame(env,"parseIntervals",200,e) })?
        };
        let excl = {
            let _caller = crate::java_stack_trace::CallerScope::enter(&[site("parseIntervals", 206)]);
            loadIntervals(
                env,
                &self.excludeIntervalStrings,
                dict,
                false,
                merge,
                self.intervalExclusionPadding.unwrap_or(0),
            )?
        };
        if excl.contains(&GenomeLoc::UNMAPPED) {
            return Err(Failure(2, "-XL unmapped is not currently supported".into()));
        }
        if !excl.is_empty() {
            let before = coveredSize(&incl);
            incl = subtractRegions(incl, &excl);
            if incl.is_empty() {
                return Err(Failure(
                    1,
                    format!("Argument -L,-XL has a bad value: [{}], [{}]. The intervals specified for exclusion with -XL removed all territory specified by -L.",self.intervalStringsForMessage(),self.excludeIntervalStrings.join(", ")),
                ));
            }
            let excluded =
                env.new_object("java/lang/Long", "(J)V", &[coveredSize(&excl).into()])?;
            let initial = env.new_object("java/lang/Long", "(J)V", &[before.into()])?;
            self.log_interval(
                env,
                "Initial include intervals span %d loci; exclude intervals span %d loci",
                &[&initial, &excluded],
            )?;
            let removed = before - coveredSize(&incl);
            let percent = (removed as f64) / (0.01 * (before as f64));
            let removed = env.new_object("java/lang/Long", "(J)V", &[removed.into()])?;
            let percent = env.new_object("java/lang/Double", "(D)V", &[percent.into()])?;
            self.log_interval(
                env,
                "Excluding %d loci from original intervals (%.2f%% reduction)",
                &[&removed, &percent],
            )?;
        }
        let size = env.new_object("java/lang/Long", "(J)V", &[coveredSize(&incl).into()])?;
        self.log_interval(env, "Processing %d bp from intervals", &[&size])?;
        let unmapped = incl.last() == Some(&GenomeLoc::UNMAPPED);
        if unmapped {
            incl.pop();
        }
        Ok((incl, unmapped))
    }
}

use crate::command_line_program::{Argument, Cardinality};

#[allow(non_upper_case_globals)]
pub(crate) const excludeIntervalStrings: Argument = Argument {
    name: "exclude-intervals",
    short: "XL",
    kind: "String",
    cardinality: Cardinality::ManyOptional,
    doc: "One or more genomic intervals to exclude from processing",
};

#[allow(non_upper_case_globals)]
pub(crate) const intervalSetRule: Argument = Argument {
    name: "interval-set-rule",
    short: "isr",
    kind: "IntervalSetRule",
    cardinality: Cardinality::SetRule,
    doc: "Set merging approach to use for combining interval inputs",
};

#[allow(non_upper_case_globals)]
pub(crate) const intervalMergingRule: Argument = Argument {
    name: "interval-merging-rule",
    short: "imr",
    kind: "IntervalMergingRule",
    cardinality: Cardinality::MergeRule,
    doc: "Interval merging rule for abutting intervals",
};

#[allow(non_upper_case_globals)]
pub(crate) const intervalPadding: Argument = Argument {
    name: "interval-padding",
    short: "ip",
    kind: "Integer",
    cardinality: Cardinality::Zero,
    doc: "Amount of padding (in bp) to add to each interval you are including.",
};

#[allow(non_upper_case_globals)]
pub(crate) const intervalExclusionPadding: Argument = Argument {
    name: "interval-exclusion-padding",
    short: "ixp",
    kind: "Integer",
    cardinality: Cardinality::Zero,
    doc: "Amount of padding (in bp) to add to each interval you are excluding.",
};

impl<S: IntervalString> IntervalArgumentCollection<S> {
    fn log_interval(&self, env: &mut JNIEnv, pattern: &str, args: &[&JObject]) -> HtsResult<()> {
        let message = crate::logging_utils::format(env, pattern, args)?;
        if !self.use_walker_logger {
            eprintln!("{message}");
            return Ok(());
        }
        crate::logging_utils::log(
            env,
            "org.broadinstitute.hellbender.cmdline.argumentcollections.IntervalArgumentCollection",
            "info",
            &message,
        )
    }
}
