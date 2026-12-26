//! Per-context alternate observations at depth one.
#![allow(non_snake_case)]
use crate::{
    f1r2_filter_constants::{BIN_NAME, MIDDLE_INDEX},
    nucleotide::Nucleotide,
    read_orientation::ReadOrientation,
};
use ruhtsjdk::htsjdk::samtools::util::Histogram;

pub(crate) struct DepthOneHistograms {
    maxDepth: i32,
    bins: [Option<Histogram<i32>>; 8],
}

impl DepthOneHistograms {
    pub(crate) fn new(context: &str, maxDepth: i32) -> Self {
        let mut bins = std::array::from_fn(|_| None);
        let reference = Nucleotide::decode(context.as_bytes()[MIDDLE_INDEX]);
        for alt in Nucleotide::STANDARD_BASES {
            if alt == reference {
                continue;
            }
            for orientation in ReadOrientation::values() {
                let mut h = Histogram::withLabels(
                    BIN_NAME,
                    format!("{context}_{}_{orientation:?}", alt.encodeAsString()),
                );
                h.prefillBins(1..=maxDepth);
                bins[Self::index(alt, orientation)] = Some(h);
            }
        }
        Self { maxDepth, bins }
    }

    fn index(alt: Nucleotide, orientation: ReadOrientation) -> usize {
        alt.ordinal() * ReadOrientation::SIZE + usize::from(orientation == ReadOrientation::F2R1)
    }

    pub(crate) fn increment(&mut self, alt: Nucleotide, orientation: ReadOrientation, depth: i32) {
        self.bins[Self::index(alt, orientation)]
            .as_mut()
            .expect("non-reference base")
            .increment(depth.min(self.maxDepth));
    }

    // DepthOneHistograms.java uses a HashMap<Pair<enum,enum>,...>. Identity
    // hashes are JVM-specific, so keep labels with data in declaration order.
    pub(crate) fn getHistograms(self) -> impl Iterator<Item = Histogram<i32>> {
        self.bins.into_iter().flatten()
    }
}
