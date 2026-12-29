//! IntervalOverlapReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) mod native {
    use crate::{
        failure::{Failure, HtsResult},
        one_shot_logger::OneShotLogger,
        read_walker_native::{intervals, mapped, IntervalSource},
    };
    use ruhtsjdk::htsjdk::samtools::{QueryInterval, SAMRecord, SAMSequenceDictionary};
    use std::sync::OnceLock;

    pub(crate) struct IntervalOverlapReadFilter<'a> {
        strings: &'a [String],
        warning: OneShotLogger,
        warn: bool,
        detector: OnceLock<(Vec<QueryInterval>, bool)>,
    }

    impl<'a> IntervalOverlapReadFilter<'a> {
        pub(crate) fn new(strings: &'a [String], warn: bool) -> Self {
            Self {
                strings,
                warning: OneShotLogger::new("IntervalOverlapReadFilter"),
                warn,
                detector: OnceLock::new(),
            }
        }

        // Initialize only after all earlier filters have admitted a read.
        // The filter's UNION/ALL intervals are independent of traversal -L/-XL.
        #[allow(non_snake_case)]
        fn getDetector(&self, dict: &SAMSequenceDictionary, inverted: bool) -> HtsResult<&(Vec<QueryInterval>, bool)> {
            if let Some(detector) = self.detector.get() {
                return Ok(detector);
            }
            self.warning.warn(self.warn, "You are using the IntervalOverlapReadFilter to subset your input, this is a very slow operation and it will usually be preferable to use the '-L' command or provide an interval list file for a sorted and indexed input file");
            // ReadFilterNegate leaves the underlying filter's header unset.
            if inverted {
                return Err(Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSequenceDictionary()\" because \"this.samHeader\" is null".into()));
            }
            let detector = intervals(self.strings, dict, 0, IntervalSource::Filter)?;
            Ok(self.detector.get_or_init(|| detector))
        }

        pub(crate) fn test(&self, read: &SAMRecord, dict: &SAMSequenceDictionary, inverted: bool) -> HtsResult<bool> {
            let (ranges, unmapped) = self.getDetector(dict, inverted)?;
            if !mapped(read) {
                return Ok(*unmapped);
            }
            // Merged closed intervals are sorted and disjoint per contig.
            let index = dict.getSequenceIndex(read.getReferenceName());
            let start = read.getAlignmentStart();
            let i = ranges.partition_point(|iv| {
                iv.referenceIndex < index || iv.referenceIndex == index && iv.end < start
            });
            let Some(iv) = ranges.get(i).filter(|iv| iv.referenceIndex == index) else {
                return Ok(false);
            };
            Ok(iv.start <= read.getAlignmentEnd().map_err(|e| Failure(3, e.to_string()))?)
        }
    }
}
