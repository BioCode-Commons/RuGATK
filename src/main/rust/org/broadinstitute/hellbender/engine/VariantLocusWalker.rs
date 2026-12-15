//! The driving iterator and the FeatureManager query reader have separate
//! lifetimes, iterators and caches, even when they read the same workspace.
#![allow(non_snake_case)]
use crate::{
    feature_data_source::{logCacheOnClose, IndexedFeatureSource, ReaderOrigin},
    feature_input::FeatureInput,
    feature_interval_iterator::{consume, IteratorMethods},
    feature_manager::FeatureManager,
    genomicsdb_options::GenomicsDBOptions,
    interval_locus_iterator::IntervalLocusIterator,
    reference_types::{pending, Failure, HtsResult},
    sharded_interval_iterator::ShardedIntervalIterator,
    simple_interval::SimpleInterval,
    variant_walker::{VariantWalker, DRIVING_VARIANT_FILE},
    variant_walker_base::VariantWalkerBase,
};
use jni::{objects::JObject, JNIEnv};

pub struct VariantLocusWalker<'a> {
    input: FeatureInput<'a>,
    driving: IndexedFeatureSource,
}

/// The variant argument is itself the Locatable for singleton calls.
/// A grouped call uses the single-base interval as its Locatable.
struct VariantApply<F>(F);
impl<F> VariantWalker for VariantApply<F>
where
    F: FnMut(&mut JNIEnv, &SimpleInterval, &JObject, &JObject) -> HtsResult<()>,
{
    fn apply(&mut self, env: &mut JNIEnv, variant: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
        let list = env.call_static_method(
            "java/util/Collections", "singletonList", "(Ljava/lang/Object;)Ljava/util/List;",
            &[variant.into()],
        )?.l()?;
        (self.0)(env, loc, variant, &list)
    }
}

impl<'a> VariantLocusWalker<'a> {
    /// Pass the cached value of the tool's getGenomicsDBOptions to both sources.
    pub fn initializeDrivingVariants(
        env: &mut JNIEnv,
        features: &mut FeatureManager,
        path: &'a str,
        options: GenomicsDBOptions,
    ) -> HtsResult<Self> {
        let input = FeatureInput::named(path, DRIVING_VARIANT_FILE);
        let codec = std::cell::OnceCell::new();
        let driving = env.with_local_frame(64, |env| {
            IndexedFeatureSource::openFrom(env, input, options, ReaderOrigin::LocusDriving(&codec))
        })?;
        let walker = Self { input, driving };
        if let Err(error) = features.addFrom(env, path, Some(DRIVING_VARIANT_FILE), options, ReaderOrigin::LocusQuery(codec.get())) {
            let error = pending(env, error);
            let _ = walker.closeDriving(env);
            return Err(error);
        }
        Ok(walker)
    }

    pub fn getDrivingVariantsFeatureInput(&self) -> (&'a str, &'static str) {
        (self.input.getFeaturePath(), DRIVING_VARIANT_FILE)
    }

    pub fn getSequenceDictionaryForDrivingVariants(&self) -> Option<&JObject<'static>> {
        self.driving.dict.as_ref().map(|r| r.as_obj())
    }

    pub fn getHeaderForVariants<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let header = env.call_method(self.driving.reader.as_obj(), "getHeader", "()Ljava/lang/Object;", &[])?.l()?;
        if header.is_null() || !env.is_instance_of(&header, "htsjdk/variant/vcf/VCFHeader")? {
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Header for {} is not in VCF header format",
                self.input.getFeaturePath(),
            )));
        }
        Ok(header)
    }

    pub fn validateTraversalIntervals(&self, intervals: &[SimpleInterval]) -> HtsResult<()> {
        if !intervals.is_empty() && !self.driving.queryable {
            return Err(Failure(2, format!(
                "Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",
                self.input.getFeaturePath(),
            )));
        }
        Ok(())
    }

    /// GenotypeGVCFs selects this mode unless non-variant or forced sites
    /// were requested. Intervals are the resolved, transformed user intervals.
    pub fn traverseByVariant(
        &mut self,
        env: &mut JNIEnv,
        intervals: &[SimpleInterval],
        apply: impl FnMut(&mut JNIEnv, &SimpleInterval, &JObject, &JObject) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.validateTraversalIntervals(intervals)?;
        let mut walker = VariantApply(apply);
        let reader = self.driving.reader.as_obj();
        let methods = IteratorMethods::new(env)?;
        walker.traverse(env, |env, walker, pipeline| {
            if intervals.is_empty() {
                let it = env.call_method(reader, "iterator", "()Lhtsjdk/tribble/CloseableTribbleIterator;", &[])?.l()?;
                return consume(env, &it, None, walker, pipeline, &methods);
            }
            let mut previous = None;
            for interval in intervals {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    let contig = env.new_string(interval.getContig())?;
                    let it = env.call_method(
                        reader, "query",
                        "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
                        &[(&contig).into(), interval.getStart().into(), interval.getEnd().into()],
                    )?.l()?;
                    consume(env, &it, previous, walker, pipeline, &methods)
                })?;
                previous = Some(interval);
            }
            Ok(())
        })
    }

    /// Supply getTraversalIntervals(), including the reference intervals
    /// when the user did not specify any. Empty shards do not visit loci.
    pub fn traverseByLocus(
        &mut self,
        env: &mut JNIEnv,
        intervals: &[SimpleInterval],
        apply: impl FnMut(&mut JNIEnv, &SimpleInterval, &JObject, &JObject) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.validateTraversalIntervals(intervals)?;
        let mut walker = VariantApply(apply);
        let pipeline = VariantWalkerBase::new(&walker);
        let size = VariantWalkerBase::DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES;
        let mut shards = ShardedIntervalIterator::new(intervals.iter(), size)?;
        while shards.hasNext() {
            let shard = shards.next()?;
            let stop = shard.getEnd();
            env.with_local_frame(16, |env| self.driving.queryAndPrefetch(env, &shard))?;
            if self.driving.cache.getCachedFeaturesUpToStopPosition(stop).next().is_none() {
                continue;
            }
            let mut loci = Self::getLocusStream(shard)?;
            while loci.hasNext() {
                let locus = loci.next()?;
                let pos = locus.getStart();
                self.driving.queryAndPrefetch(env, &locus)?;
                let mut records = self.driving.cache.getCachedFeaturesUpToStopPosition(pos).peekable();
                if records.peek().is_none() {
                    continue;
                }
                env.with_local_frame(24, |env| -> HtsResult<()> {
                    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
                    let mut nonempty = false;
                    for (_, record) in records {
                        let record = env.new_local_ref(record)?;
                        if let Some(vc) = pipeline.getTransformedVariantStream(env, record)? {
                            let vc = env.auto_local(vc);
                            env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&*vc).into()])?;
                            nonempty = true;
                        }
                    }
                    if nonempty {
                        let contig = env.new_string(locus.getContig())?;
                        let loc = env.new_object(
                            "htsjdk/samtools/util/Interval", "(Ljava/lang/String;II)V",
                            &[(&contig).into(), pos.into(), pos.into()],
                        )?;
                        (walker.0)(env, &locus, &loc, &list)?;
                    }
                    Ok(())
                })?;
            }
        }
        Ok(())
    }

    fn getLocusStream(requestedInterval: SimpleInterval) -> HtsResult<IntervalLocusIterator> {
        IntervalLocusIterator::new(Some(vec![requestedInterval]))
    }

    fn closeDriving(self, env: &mut JNIEnv) -> HtsResult<()> {
        let stats = logCacheOnClose(env, self.input, self.driving.cache.statistics)
            .map_err(|error| pending(env, error));
        let closed = env.call_method(self.driving.reader.as_obj(), "close", "()V", &[])
            .map(|_| ()).map_err(|error| pending(env, error.into()));
        stats.and(closed)
    }

    /// The feature manager owns the second source. Close it before the
    /// independently opened driving reader, including on traversal failure.
    pub fn onShutdown(self, env: &mut JNIEnv, features: &mut FeatureManager) -> HtsResult<()> {
        let result = features.close(env).map_err(|error| pending(env, error));
        result.and(self.closeDriving(env))
    }
}
