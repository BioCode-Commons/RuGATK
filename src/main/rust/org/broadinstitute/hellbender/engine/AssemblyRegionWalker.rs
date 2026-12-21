//! Indexed read shards and the default activity-profile path, excluding
//! optional pileup annotation storage and variant calling inside a region.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::ActivityProfileState,
    alignment_context_iterator_builder::{samplesFromHeader, AlignmentContextIteratorBuilder},
    assembly_region::AssemblyRegion,
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_iterator::AssemblyRegionIterator,
    band_pass_activity_profile::{BandPassActivityProfile, DEFAULT_SIGMA, MAX_FILTER_SIZE},
    gatk_tool::{GATKTool, ReadSourceArguments},
    genome_loc::GenomeLoc,
    haplotype_caller_engine::{makeStandardHCReadFilters, makeStandardHCReadTransformer},
    locus_iterator_by_state::LocusRead,
    multi_interval_local_read_shard::MultiIntervalLocalReadShard,
    positional_downsampler::PositionalDownsampler,
    read_filter_library::{testWithDescriptor, FilterContext},
    read_filtering_iterator::ReadIterator,
    read_pileup::ReadPileup,
    read_walker::source::{getHeader, Header},
    reference_types::{dictionary, Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
    simple_interval::SimpleInterval,
};
use jni::{objects::JObject, JNIEnv};

fn makeReadShards(
    env: &mut JNIEnv,
    header: &Header,
    dict: &JObject,
    intervals: &[SimpleInterval],
    padding: i32,
) -> HtsResult<Vec<MultiIntervalLocalReadShard>> {
    let mut grouped = std::collections::BTreeMap::new();
    for span in intervals {
        let (index, (_, length)) = header
            .seqs
            .iter()
            .enumerate()
            .find(|(_, s)| s.0 == span.getContig())
            .ok_or_else(|| {
                Failure(
                    2,
                    format!(
                        "Contig {} not found in provided dictionary",
                        span.getContig()
                    ),
                )
            })?;
        grouped
            .entry(index)
            .or_insert_with(Vec::new)
            .push(GenomeLoc {
                index: index as i32,
                start: span.getStart(),
                stop: span.getEnd(),
                length: *length,
            });
    }
    grouped
        .into_values()
        .map(|v| MultiIntervalLocalReadShard::new(env, v, padding, dict))
        .collect()
}

fn createDownsampler(
    env: &mut JNIEnv,
    header: &JObject,
    maxReadsPerAlignmentStart: i32,
    nonRandomDownsamplingMode: bool,
) -> HtsResult<Option<PositionalDownsampler>> {
    (maxReadsPerAlignmentStart > 0)
        .then(|| {
            PositionalDownsampler::withMode(
                env,
                maxReadsPerAlignmentStart,
                header,
                nonRandomDownsamplingMode,
            )
        })
        .transpose()
}

pub trait AssemblyRegionEvaluator {
    fn onTraversalStart(&mut self, _env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
        Ok(())
    }
    fn isActive(
        &mut self,
        env: &mut JNIEnv,
        locus: SimpleInterval,
        pileup: &ReadPileup<LocusRead>,
        single: Option<&str>,
    ) -> HtsResult<ActivityProfileState>;
    fn apply(&mut self, env: &mut JNIEnv, region: AssemblyRegion) -> HtsResult<()>;
}

pub struct ShardTraversal<'a> {
    pub inputs: &'a [String],
    pub indices: &'a [String],
    /// Resolved traversal intervals in the reads dictionary.
    pub intervals: &'a [SimpleInterval],
    pub assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
    pub nonRandomDownsamplingMode: bool,
    pub samplesToKeep: &'a [String],
}

impl ShardTraversal<'_> {
    pub fn traverse(
        &self,
        env: &mut JNIEnv,
        reference: &JObject,
        evaluator: &mut impl AssemblyRegionEvaluator,
    ) -> HtsResult<()> {
        self.withReads(env,reference,|env,engine,sam| {
            self.traverseReads(env,engine,sam,None,evaluator)
        })
    }

    /// Open the input once. Callers may configure their engines and writers from
    /// this merged header before any read filters or downsamplers are created.
    pub(crate) fn withReads<'j>(
        &self,
        env:&mut JNIEnv<'j>,
        reference:&JObject,
        visit:impl FnOnce(&mut JNIEnv<'j>,&GATKTool<'j>,&JObject)->HtsResult<()>,
    )->HtsResult<()> {
        let options = ReadSourceArguments {
            inputs: self.inputs,
            indices: self.indices,
            stringency: Some("SILENT"),
            cache_indices: true,
            cloud_data: 40,
            cloud_index: -1,
        };
        let (engine, _) = GATKTool::initializeVariantReads(env, &options, Some(reference))?;
        let result=engine.getHeaderForReads(env).and_then(|sam|visit(env,&engine,&sam));
        result.and(engine.close(env))
    }

    pub(crate) fn traverseReads<'j>(
        &self,
        env:&mut JNIEnv<'j>,
        engine:&GATKTool<'j>,
        sam:&JObject,
        configured:Option<&crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor>,
        evaluator:&mut impl AssemblyRegionEvaluator,
    )->HtsResult<()> {
        evaluator.onTraversalStart(env, sam)?;
        let header = getHeader(env, sam)?;
        let dict = dictionary(env, sam)?;
        let samples = samplesFromHeader(env, sam)?;
        let single = if samples.len() == 1 {
            samples[0].as_deref()
        } else {
            None
        };
        let mut standard;
        let filters=if let Some(filters)=configured {
            filters
        } else {
            standard=makeStandardHCReadFilters();
            if !self.samplesToKeep.is_empty(){
                standard.arguments.insert("sample", self.samplesToKeep.to_vec());
            }
            &standard
        };
        let mut resolved=crate::read_walker::resolvedReadFilters(filters);
        if configured.is_none() && !self.samplesToKeep.is_empty(){
            resolved.push(crate::read_walker::Filter {
                name: "SampleReadFilter",
                invert: false,
                failed: 0,
            });
        }
        // AssemblyRegionWalker.traverse shares one counting filter across all shards.
        let mut total = 0_u64;
        let mut context = FilterContext::default();
        let methods = Methods::new(env)?;
        let shards = makeReadShards(
            env,
            &header,
            &dict,
            self.intervals,
            self.assemblyRegionArgs.assemblyRegionPadding,
        )?;
        for shard in shards {
            let sampler = createDownsampler(
                env,
                sam,
                self.assemblyRegionArgs.maxReadsPerAlignmentStart,
                self.nonRandomDownsamplingMode,
            )?;
            engine.reads.setTraversalBoundsFrom(env, self.inputs, &[])?;
            let Some(it) = engine
                .reads
                .query_iterator(env, Some(&shard.paddedIntervals))?
            else {
                continue;
            };
            let it = env.auto_local(it);
            let result = (|| {
                let raw = env.new_global_ref(&it)?;
                let mut prefetching = true;
                let missing = JObject::null();
                let reads = MultiIntervalLocalReadShard::iterator(
                    env,
                    raw,
                    makeStandardHCReadTransformer(),
                    |env, record| {
                        env.with_local_frame(64, |env| {
                            let obj = env.new_local_ref(record)?;
                            let mut read = ReadData::new(env, &methods, obj)?;
                            total += 1;
                            let count = resolved.len();
                            for (index, filter) in resolved.iter_mut().enumerate() {
                                // ReadFilterNegate inherits setHeader and does not forward it.
                                let header_arg = if filter.invert { &missing } else { sam };
                                let pass = testWithDescriptor(
                                    filter.name, &mut read, &header, header_arg, filters, &mut context,
                                )
                                .map_err(|err| {
                                    filterFailure(read.env, err, index, count, filter.invert, prefetching)
                                })?;
                                if pass == filter.invert {
                                    filter.failed += 1;
                                    return Ok(false);
                                }
                            }
                            prefetching = false;
                            Ok(true)
                        })
                    },
                    sampler,
                )?;
                self.processReadShard(
                    env,
                    sam,
                    &dict,
                    shard.intervals,
                    reads,
                    single,
                    evaluator,
                )
            })();
            let close = env
                .call_method(&it, "close", "()V", &[])
                .map(|_| ())
                .map_err(Failure::from);
            result.and(close)?;
        }
        if configured.is_some() {
            crate::logging_utils::log(
                env,
                crate::haplotype_caller::HC,
                "info",
                &crate::read_walker::getSummaryLine(&resolved, total),
            )?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn processReadShard(
        &self,
        env: &mut JNIEnv,
        sam: &JObject,
        dict: &JObject,
        intervals: Vec<SimpleInterval>,
        reads: impl ReadIterator,
        single: Option<&str>,
        evaluator: &mut impl AssemblyRegionEvaluator,
    ) -> HtsResult<()> {
        let args = self.assemblyRegionArgs;
        let mut iter = AssemblyRegionIterator::fromShard(reads);
        let mut profile = BandPassActivityProfile::new(
            env,
            args.maxProbPropagationDistance,
            args.activeProbThreshold,
            MAX_FILTER_SIZE,
            DEFAULT_SIGMA,
            sam,
        )?;
        let mut builder = AlignmentContextIteratorBuilder::new();
        builder.setEmitEmptyLoci(true);
        let mut libs = builder.build(env, sam, Some(intervals), Some(dict), true)?;
        let mut pending = std::collections::VecDeque::<AssemblyRegion>::new();
        // AssemblyRegionIterator.next() loads one successor before returning
        // the ready region to apply(). The caller may mutate shared reads.
        let mut ready = None;
        let mut apply = |env: &mut JNIEnv,
                         contig: &str,
                         pos: i32,
                         pileup: &ReadPileup<LocusRead>,
                         iter: &mut AssemblyRegionIterator<_>| {
            env.with_local_frame(128, |env| -> HtsResult<()> {
                if let Some(end) = profile.getEnd() {
                    pending.extend(profile.popReadyAssemblyRegions(
                        env,
                        args.assemblyRegionPadding,
                        args.minAssemblyRegionSize,
                        args.maxAssemblyRegionSize,
                        pos != end.wrapping_add(1),
                    )?);
                }
                let locus = SimpleInterval::new(Some(contig), pos, pos)
                    .map_err(|e| Failure(3, e.to_string()))?;
                let state = evaluator.isActive(env, locus, pileup, single)?;
                profile.add(env, state)?;
                if let Some(mut region) = pending.pop_front_if(|r| pos > r.getPaddedSpan().getEnd())
                {
                    iter.fillNextAssemblyRegionWithReads(env, &mut region)?;
                    if let Some(previous) = ready.replace(region) {
                        evaluator.apply(env, previous)?;
                    }
                }
                Ok(())
            })
        };
        while iter.readCachingIterator().hasNext(env)? {
            let read = iter.readCachingIterator().next(env)?;
            libs.pushSAMRecord(env, read.as_obj(), &mut |env, c, p, pu| {
                apply(env, c, p, pu, &mut iter)
            })?;
        }
        libs.finish(env, &mut |env, c, p, pu| apply(env, c, p, pu, &mut iter))?;
        if !profile.isEmpty() {
            pending.extend(profile.popReadyAssemblyRegions(
                env,
                args.assemblyRegionPadding,
                args.minAssemblyRegionSize,
                args.maxAssemblyRegionSize,
                true,
            )?);
        }
        for mut region in pending {
            env.with_local_frame(64, |env| -> HtsResult<()> {
                iter.fillNextAssemblyRegionWithReads(env, &mut region)?;
                if let Some(previous) = ready.replace(region) {
                    evaluator.apply(env, previous)?;
                }
                Ok(())
            })?;
        }
        if let Some(last) = ready {
            evaluator.apply(env, last)?;
        }
        Ok(())
    }
}

/// The shard iterator calls the typed CountingReadFilter predicate directly,
/// without the Predicate<Object> bridge used by ReadWalker streams.
#[cold]
fn filterFailure(
    env: &mut JNIEnv,
    err: Failure,
    index: usize,
    count: usize,
    invert: bool,
    prefetching: bool,
) -> Failure {
    use crate::java_stack_trace::{diagnostic, Site};
    if err.0 != 3 {
        return err;
    }
    let mut frames = crate::counting_read_filter::typed_test_callers(index, count, invert);
    let read = |method, line| Site::new(
        "org.broadinstitute.hellbender.utils.iterators.ReadFilteringIterator",
        method, "ReadFilteringIterator.java", line,
    );
    frames.push(read("loadNextRead", 54));
    if prefetching {
        frames.extend([
            read("<init>", 32),
            Site::new("org.broadinstitute.hellbender.engine.MultiIntervalLocalReadShard",
                "iterator", "MultiIntervalLocalReadShard.java", 141),
            Site::new("org.broadinstitute.hellbender.engine.AssemblyRegionIterator",
                "<init>", "AssemblyRegionIterator.java", 88),
            Site::new("org.broadinstitute.hellbender.engine.AssemblyRegionWalker",
                "processReadShard", "AssemblyRegionWalker.java", 188),
            Site::new("org.broadinstitute.hellbender.engine.AssemblyRegionWalker",
                "traverse", "AssemblyRegionWalker.java", 173),
        ]);
    } else {
        frames.push(read("next", 47));
    }
    diagnostic(env, err, &frames)
}
