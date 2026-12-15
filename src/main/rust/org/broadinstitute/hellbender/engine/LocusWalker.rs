//! Shared locus traversal. Apply read predicates before LIBS, but count progress per locus.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::{cli::Options, GATKTool},
    java_stack_trace::{CallerScope, Site},
    locus_iterator_by_state::{LocusIteratorByState, LocusRead},
    progress_meter::ProgressMeter,
    read_pileup::ReadPileup,
    reference_context::ReferenceContext,
    reference_data_source::ReferenceDataSource,
    reference_file_source::ReferenceFileSource,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{objects::JObject, JNIEnv};

const CLASS: &str = "org.broadinstitute.hellbender.engine.LocusWalker";
pub(crate) const MAX_DEPTH_PER_SAMPLE_NAME: &str = "max-depth-per-sample";

pub(crate) struct LocusWalker<'a, 'j> {
    pub owner: &'static str,
    pub options: &'a Options,
    pub maxDepthPerSample: i32,
    pub engine: &'a GATKTool<'j>,
    pub reference: Option<&'a mut ReferenceFileSource>,
    pub meter: &'a mut ProgressMeter,
}

impl<'j> LocusWalker<'_, 'j> {
    fn getDownsamplingInfo(&self) -> HtsResult<i32> {
        if self.maxDepthPerSample < 0 {
            let mut frames = vec![
                Site::new(CLASS, "getDownsamplingInfo", "LocusWalker.java", 118),
                Site::new(CLASS, "getAlignmentContextIterator", "LocusWalker.java", 177),
                Site::new(CLASS, "traverse", "LocusWalker.java", 149),
            ];
            frames.extend(CallerScope::frames());
            return Err(Failure(1, format!("Argument {MAX_DEPTH_PER_SAMPLE_NAME} has a bad value: {}. should be a positive number", self.maxDepthPerSample))
                .with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue", &frames));
        }
        Ok(self.maxDepthPerSample)
    }
    /// Select the quality array only when the consumer examines pileup qualities.
    /// Filters always see the original record before this projection.
    pub(crate) fn traverse<const KEEP_QUALITIES: bool>(
        &mut self,
        env: &mut JNIEnv<'j>,
        header: &JObject,
        mut apply: impl for<'p> FnMut(
            &mut JNIEnv<'p>,
            &ReadPileup<LocusRead>,
            &mut ReferenceContext<'_, 'p>,
        ) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut loci = LocusIteratorByState::new(
            env,
            header,
            self.getDownsamplingInfo()?,
            self.engine.bounds.as_ref(),
        )?;
        let _scope = CallerScope::enter(&[
            Site::new(CLASS, "traverse", "LocusWalker.java", 152),
            Site::new(
                "java.base/java.util.Iterator",
                "forEachRemaining",
                "Iterator.java",
                133,
            ),
            Site::new(CLASS, "lambda$traverse$0", "LocusWalker.java", 154),
        ]);
        let mut locus =
            |env: &mut JNIEnv, contig: &str, pos: i32, pileup: &ReadPileup<LocusRead>| {
                let interval = SimpleInterval::new(Some(contig), pos, pos)
                    .map_err(|e| Failure(3, e.to_string()))?;
                let source = self
                    .reference
                    .as_deref_mut()
                    .map(|r| r as &mut dyn ReferenceDataSource);
                let mut context = ReferenceContext::new(source, Some(interval));
                apply(env, pileup, &mut context)?;
                self.meter
                    .update(env, |_| Ok(Some((contig.to_owned(), pos))))
            };
        let summary = crate::read_walker::traverseFiltered(
            env,
            self.engine,
            self.options,
            header,
            None,
            |read| loci.push::<KEEP_QUALITIES>(read, &mut locus),
        )?;
        loci.finish(env, &mut locus)?;
        crate::logging_utils::log(env, self.owner, "info", &summary)?;
        Ok(())
    }
}
