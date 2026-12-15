//! IntervalOverlappingIterator for the ordered, nonempty pileups supplied by LIBS.
//! next() advances the source before returning the saved pileup. Reservoir
//! selection and the consuming walker can draw from the same random stream.
#![allow(non_snake_case)]
use crate::{
    alignment_context_iterator_builder::site as builder, interval_utils::compareLocatables,
    java_stack_trace::Site, reference_types::Failure, simple_interval::SimpleInterval,
};
use crate::{
    alignment_state_machine::AlignmentStateMachine, gatk_tool::TraversalBounds,
    locus_iterator_by_state::LocusRead, read_pileup::ReadPileup, reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::HashMap;

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.iterators.IntervalOverlappingIterator",
        method,
        "IntervalOverlappingIterator.java",
        line,
    )
}
fn constructionError(error: Failure, line: i32) -> Failure {
    let e = site("<init>", line).native(error);
    builder("build", 71).native(builder("createAlignmentContextIterator", 120).native(e))
}

enum Selection {
    // The CLI resolves and merges traversal bounds before constructing LIBS.
    Resolved {
        ranges: HashMap<String, Vec<(i32, i32)>>,
        lastContig: Option<String>,
    },
    // The builder also accepts an unfiltered stream. Keep its input order and
    // only validate contigs when a nonoverlapping context reaches comparison.
    Ordered {
        intervals: std::vec::IntoIter<SimpleInterval>,
        dictionary: GlobalRef,
    },
}

pub(crate) struct IntervalOverlappingIterator {
    selection: Selection,
    next: Vec<AlignmentStateMachine>,
    pub(crate) exhausted: bool,
    pub(crate) skipping: bool,
}

impl IntervalOverlappingIterator {
    pub(crate) fn new((ranges, _): &TraversalBounds) -> Self {
        let mut grouped: HashMap<String, Vec<(i32, i32)>> = HashMap::new();
        for (c, l, r) in ranges {
            grouped.entry(c.clone()).or_default().push((*l, *r));
        }
        for intervals in grouped.values_mut() {
            intervals.sort_unstable();
            let mut end = i32::MIN;
            for (_, r) in intervals {
                end = end.max(*r);
                *r = end;
            }
        }
        Self {
            selection: Selection::Resolved {
                ranges: grouped,
                lastContig: ranges.last().map(|(c, _, _)| c.clone()),
            },
            next: Vec::new(),
            exhausted: false,
            skipping: false,
        }
    }
    pub(crate) fn fromIntervals(
        env: &mut JNIEnv,
        header: &JObject,
        intervals: Vec<SimpleInterval>,
    ) -> HtsResult<Self> {
        let dictionary = crate::instance_method::invoke!(
            env,
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[]
        )?
        .l()?;
        let dictionary = env.auto_local(dictionary);
        if intervals.is_empty() {
            let error = Failure(
                3,
                concat!(
                    "java.lang.IllegalArgumentException: The collection is empty: ",
                    "collection must not be null or empty."
                )
                .into(),
            );
            let non_empty = |line| {
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonEmpty",
                    "Utils.java",
                    line,
                )
            };
            return Err(constructionError(
                non_empty(726).native(non_empty(674).native(error)),
                46,
            ));
        }
        Ok(Self {
            selection: Selection::Ordered {
                intervals: intervals.into_iter(),
                dictionary: env.new_global_ref(&dictionary)?,
            },
            next: Vec::new(),
            exhausted: false,
            skipping: false,
        })
    }
    pub(crate) fn hasNext(&self) -> bool {
        !self.next.is_empty()
    }
    pub(crate) fn advance(
        &mut self,
        env: &mut JNIEnv,
        pileup: &mut Vec<AlignmentStateMachine>,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some(first) = pileup.first() else {
            return Ok(());
        };
        let contig = first.getContig();
        let pos = first.getGenomePosition();
        match &mut self.selection {
            Selection::Resolved { ranges, lastContig } => {
                let ranges = ranges.get(contig).map_or(&[][..], Vec::as_slice);
                let i = ranges.partition_point(|(left, _)| *left <= pos);
                self.skipping = i == 0 || ranges[i - 1].1 < pos;
                self.exhausted = self.skipping
                    && lastContig.as_deref() == Some(contig)
                    && ranges.last().is_some_and(|&(_, end)| pos > end);
            }
            Selection::Ordered {
                intervals,
                dictionary,
            } => {
                self.skipping = true;
                while let Some(current) = intervals.as_slice().first() {
                    if current.getContig() == contig
                        && (current.getStart()..=current.getEnd()).contains(&pos)
                    {
                        self.skipping = false;
                        break;
                    }
                    let comparison =
                        compareLocatables(env, current, (contig, pos, pos), dictionary.as_obj())
                            .map_err(|e| {
                                let err = site("advance", 82).native(e);
                                if self.next.is_empty() {
                                    constructionError(err, 52)
                                } else {
                                    site("next", 19).native(site("next", 66).native(err))
                                }
                            })?;
                    if !comparison.is_lt() {
                        break;
                    }
                    intervals.next();
                }
                self.exhausted = intervals.len() == 0;
            }
        }
        if self.skipping {
            if self.exhausted {
                self.deliver(env, apply)?;
            }
            pileup.clear();
            return Ok(());
        }
        self.deliver(env, apply)?;
        std::mem::swap(&mut self.next, pileup);
        Ok(())
    }
    pub(crate) fn deliver(
        &mut self,
        env: &mut JNIEnv,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some(first) = self.next.first() else {
            return Ok(());
        };
        let elements = self
            .next
            .iter()
            .map(AlignmentStateMachine::pileupAtCursor)
            .collect::<Vec<_>>();
        env.with_local_frame(32, |env| {
            apply(
                env,
                first.getContig(),
                first.getGenomePosition(),
                &ReadPileup::new(&elements),
            )
        })?;
        self.next.clear();
        Ok(())
    }
}
