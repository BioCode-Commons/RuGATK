#![allow(non_snake_case)]
use crate::{
    genome_loc::GenomeLoc,
    interval_utils::{convertGenomeLocsToSimpleIntervals, selection::getIntervalsWithFlanks},
    iupac_read_transformer::IUPACReadTransformer,
    positional_downsampler::PositionalDownsampler,
    read_filtering_iterator::{ReadFilteringIterator, ReadIterator},
    read_transforming_iterator::ReadTransformingIterator,
    reads_downsampling_iterator::ReadsDownsamplingIterator,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
pub(crate) struct MultiIntervalLocalReadShard {
    pub intervals: Vec<SimpleInterval>,
    pub paddedIntervals: Vec<(String, i32, i32)>,
}
impl MultiIntervalLocalReadShard {
    pub fn new(
        env: &mut JNIEnv,
        locs: Vec<GenomeLoc>,
        padding: i32,
        dict: &JObject,
    ) -> HtsResult<Self> {
        if padding < 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: intervalPadding must be >= 0".into(),
            ));
        }
        let regular = getIntervalsWithFlanks(env, locs.clone(), 0)?;
        let extended = getIntervalsWithFlanks(env, locs, padding)?;
        let intervals = convertGenomeLocsToSimpleIntervals(env, &regular, dict)?;
        let paddedIntervals = convertGenomeLocsToSimpleIntervals(env, &extended, dict)?
            .into_iter()
            .map(|s| (s.getContig().to_owned(), s.getStart(), s.getEnd()))
            .collect();
        Ok(Self {
            intervals,
            paddedIntervals,
        })
    }

    pub fn iterator<'a>(
        env: &mut JNIEnv,
        it: GlobalRef,
        mut transformer: IUPACReadTransformer,
        filter: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<bool> + 'a,
        downsampler: Option<PositionalDownsampler>,
    ) -> HtsResult<Box<dyn ReadIterator + 'a>> {
        let reads = ReadTransformingIterator::new(it, move |env, r| transformer.apply(env, r))?;
        let filtered = ReadFilteringIterator::new(env, reads, filter)?;
        if let Some(sampler) = downsampler {
            Ok(Box::new(ReadsDownsamplingIterator::new(
                env, filtered, sampler,
            )?))
        } else {
            Ok(Box::new(filtered))
        }
    }
}
impl ReadIterator for Box<dyn ReadIterator + '_> {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        (**self).hasNext(env)
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        (**self).next(env)
    }
    fn isNull(&self) -> bool {
        (**self).isNull()
    }
}
