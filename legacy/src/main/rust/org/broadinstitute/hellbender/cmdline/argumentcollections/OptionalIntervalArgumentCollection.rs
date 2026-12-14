//! OptionalIntervalArgumentCollection from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::command_line_program::{Argument, Cardinality};
use crate::interval_argument_collection::IntervalArgumentCollection;
use crate::java_stack_trace::Site;
use crate::reference_types::{Failure, HtsResult};

pub(crate) type OptionalIntervalArgumentCollection = IntervalArgumentCollection<Option<String>>;

impl OptionalIntervalArgumentCollection {
    pub(crate) fn getIntervalStrings(&mut self) -> &mut Vec<Option<String>> {
        &mut self.intervalStrings
    }

    pub(crate) fn addToIntervalStrings(&mut self, newInterval: Option<String>) -> HtsResult<()> {
        if self.traversalParameters.get().is_some() {
            let error = Failure(3, "java.lang.IllegalStateException: addToIntervalStrings() cannot be called after interval parsing is complete".into());
            let error = Site::new(
                "org.broadinstitute.hellbender.utils.Utils",
                "validate",
                "Utils.java",
                814,
            )
            .native(error);
            return Err(Site::new("org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalIntervalArgumentCollection",
                "addToIntervalStrings", "OptionalIntervalArgumentCollection.java", 30).native(error));
        }
        self.getIntervalStrings().push(newInterval);
        Ok(())
    }
}

#[allow(non_upper_case_globals)]
pub(crate) const intervalStrings: Argument = Argument {
    name: "intervals",
    short: "L",
    kind: "String",
    cardinality: Cardinality::ManyOptional,
    doc: "One or more genomic intervals over which to operate",
};
