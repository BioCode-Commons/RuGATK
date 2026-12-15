//! Merge one-base intervals with the unfiltered stream of LIBS contexts.
//! A callback is the return point of next(): hold the result until the next
//! interval's source context is ready, including across gaps between reads.
#![allow(non_snake_case)]
use crate::{alignment_context_iterator_builder::site as builder, java_stack_trace::Site};
use crate::{
    alignment_state_machine::AlignmentStateMachine,
    instance_method::invoke,
    interval_locus_iterator::IntervalLocusIterator,
    locus_iterator_by_state::LocusRead,
    read_pileup::ReadPileup,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.locusiterator.IntervalAlignmentContextIterator",
        method,
        "IntervalAlignmentContextIterator.java",
        line,
    )
}
fn constructionError(error: Failure, line: i32) -> Failure {
    let e = site("<init>", line).native(error);
    builder("build", 71).native(builder("createAlignmentContextIterator", 118).native(e))
}

struct Context {
    locus: SimpleInterval,
    states: Vec<AlignmentStateMachine>,
}
impl Context {
    fn deliver(
        &self,
        env: &mut JNIEnv,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let elements = self
            .states
            .iter()
            .map(AlignmentStateMachine::pileupAtCursor)
            .collect::<Vec<_>>();
        env.with_local_frame(32, |env| {
            apply(
                env,
                self.locus.getContig(),
                self.locus.getStart(),
                &ReadPileup::new(&elements),
            )
        })
    }
}

pub(crate) struct IntervalAlignmentContextIterator {
    intervalLocusIterator: IntervalLocusIterator,
    currentInterval: Option<SimpleInterval>,
    dictionary: GlobalRef,
    pending: Option<Context>,
    initialized: bool,
}
impl IntervalAlignmentContextIterator {
    pub(crate) fn new(
        env: &mut JNIEnv,
        header: &JObject,
        intervals: Vec<SimpleInterval>,
    ) -> HtsResult<Self> {
        let intervalLocusIterator = IntervalLocusIterator::new(Some(intervals))?;
        let dict = invoke!(
            env,
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[]
        )?
        .l()?;
        let dict = env.auto_local(dict);
        let mut it = Self {
            intervalLocusIterator,
            currentInterval: None,
            dictionary: env.new_global_ref(&dict)?,
            pending: None,
            initialized: false,
        };
        it.advanceIntervalLocus()?;
        Ok(it)
    }
    fn advanceIntervalLocus(&mut self) -> HtsResult<()> {
        self.currentInterval = if self.intervalLocusIterator.hasNext() {
            Some(self.intervalLocusIterator.next()?)
        } else {
            None
        };
        Ok(())
    }
    pub(crate) fn hasNext(&self) -> bool {
        self.currentInterval.is_some()
    }
    pub(crate) fn exhausted(&self) -> bool {
        self.initialized && !self.hasNext()
    }
    // The source is read either during construction or on the erased
    // Iterator.next() call, before the consumer gets the previous result.
    pub(crate) fn sourceFrames(&self, frames: &mut Vec<Site>) {
        frames.push(site("advanceAlignmentContext", 104));
        if self.initialized {
            frames.push(site("advanceAlignmentContextToCurrentInterval", 99));
        }
        if let Some(saved) = &self.pending {
            frames.push(site("next", if saved.states.is_empty() { 80 } else { 69 }));
            frames.push(site("next", 21));
        } else {
            frames.push(site("<init>", if self.initialized { 48 } else { 45 }));
            frames.push(builder("createAlignmentContextIterator", 118));
            frames.push(builder("build", 71));
        }
    }
    fn createEmptyAlignmentContext(interval: Option<SimpleInterval>) -> HtsResult<Context> {
        let locus = interval.ok_or_else(|| {
            let mut err = Failure(
                3,
                "java.lang.IllegalArgumentException: BUG: GenomeLoc in Alignment context is null"
                    .into(),
            );
            for frame in [
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.engine.AlignmentContext",
                    "<init>",
                    "AlignmentContext.java",
                    36,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.engine.AlignmentContext",
                    "<init>",
                    "AlignmentContext.java",
                    32,
                ),
                site("createEmptyAlignmentContext", 90),
                site("advanceAlignmentContext", 107),
            ] {
                err = frame.native(err);
            }
            constructionError(err, 45)
        })?;
        Ok(Context {
            locus,
            states: Vec::new(),
        })
    }
    fn advanceAlignmentContextToCurrentInterval(
        &self,
        env: &mut JNIEnv,
        contig: &str,
        pos: i32,
    ) -> HtsResult<bool> {
        let Some(target) = &self.currentInterval else {
            return Ok(false);
        };
        // Use the SAM header dictionary (including aliases), not the reference's
        // lexical or numeric contig order. The source and target are both points.
        let cmp = crate::interval_utils::compareLocatables(
            env,
            target,
            (contig, pos, pos),
            self.dictionary.as_obj(),
        )
        .map_err(|e| {
            let advance = site("advanceAlignmentContextToCurrentInterval", 98);
            match &self.pending {
                None => constructionError(advance.native(e), 48),
                Some(c) if c.states.is_empty() => {
                    site("next", 21).native(site("next", 75).native(e))
                }
                Some(_) => site("next", 21).native(site("next", 69).native(advance.native(e))),
            }
        })?;
        Ok(cmp.is_gt())
    }
    fn next(&mut self, states: &mut Vec<AlignmentStateMachine>) -> HtsResult<Context> {
        let target = self.currentInterval.take().ok_or_else(|| {
            site("next", 59).native(Failure(3, "java.util.NoSuchElementException".into()))
        })?;
        let matches = states.first().is_some_and(|first| {
            first.getContig() == target.getContig()
                && first.getGenomePosition() == target.getStart()
        });
        self.advanceIntervalLocus()?;
        if !matches {
            return Self::createEmptyAlignmentContext(Some(target));
        }
        // Transfer the captured cursors on a forward step. Retain them for
        // repeated targets, out-of-order intervals, or a dictionary change.
        let forward = self.currentInterval.as_ref().is_none_or(|i| {
            i.getContig() == target.getContig() && i.getStart() > target.getStart()
        });
        let states = if forward {
            std::mem::take(states)
        } else {
            states.clone()
        };
        Ok(Context {
            locus: target,
            states,
        })
    }
    pub(crate) fn advanceAlignmentContext(
        &mut self,
        env: &mut JNIEnv,
        states: &mut Vec<AlignmentStateMachine>,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if states.is_empty() {
            return Ok(());
        };
        self.initialized = true;
        while let Some(first) = states.first() {
            if !self.hasNext()
                || self.advanceAlignmentContextToCurrentInterval(
                    env,
                    first.getContig(),
                    first.getGenomePosition(),
                )?
            {
                break;
            }
            if let Some(result) = self.pending.take() {
                result.deliver(env, apply)?;
            }
            let result = self.next(states)?;
            if self.hasNext() {
                self.pending = Some(result);
            } else {
                result.deliver(env, apply)?;
            }
        }
        states.clear();
        Ok(())
    }
    pub(crate) fn finish(
        &mut self,
        env: &mut JNIEnv,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        // Even an empty interval list requests one context in the constructor.
        if !self.initialized && !self.hasNext() {
            Self::createEmptyAlignmentContext(None)?;
        }
        self.initialized = true;
        while let Some(locus) = self.currentInterval.clone() {
            self.advanceAlignmentContextToCurrentInterval(
                env,
                locus.getContig(),
                locus.getStart(),
            )?;
            if let Some(result) = self.pending.take() {
                result.deliver(env, apply)?;
            }
            let result = Self::createEmptyAlignmentContext(self.currentInterval.take())?;
            self.advanceIntervalLocus()?;
            self.pending = Some(result);
        }
        if let Some(result) = self.pending.take() {
            result.deliver(env, apply)?;
        }
        Ok(())
    }
}
