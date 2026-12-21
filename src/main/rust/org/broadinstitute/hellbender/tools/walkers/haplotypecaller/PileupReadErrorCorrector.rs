//! Pileup-based base correction on private copies of the assembly reads.
#![allow(non_snake_case)]
use crate::{
    assembly_based_caller_utils::AssemblyRead,
    digamma_cache::DigammaCache,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    locus_iterator_by_state::{LocusIteratorByState, LocusRead},
    mutect2_engine,
    nucleotide::{Counter, Nucleotide},
    pileup_element::CigarIndexError,
    read_error_corrector::ReadErrorCorrector,
    read_pileup::ReadPileup,
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};
use std::rc::Rc;

const GOOD_QUAL: i8 = 30;
const INDEL_SPAN: i32 = 15;
const INDEL_MISMATCHES: usize = 3;

type Edit = (i32, u8);

pub struct PileupReadErrorCorrector<'a, 'j> {
    logOddsThreshold: f64,
    header: &'a JObject<'j>,
    altQualBuffer: Vec<i8>,
    digamma: DigammaCache,
}

fn bounds(e: CigarIndexError) -> Failure {
    Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: {e}"))
}

fn site(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PileupReadErrorCorrector",
        "correctReads",
        "PileupReadErrorCorrector.java",
        line,
    )
}

impl ReadErrorCorrector for PileupReadErrorCorrector<'_, '_> {
    fn correctReads(
        &mut self,
        env: &mut JNIEnv,
        originalReads: &[GlobalRef],
    ) -> HtsResult<Vec<GlobalRef>> {
        self.correct(env, originalReads, None)
    }

    fn correctReadsForAssembly(
        &mut self,
        env: &mut JNIEnv,
        region: &crate::assembly_region::AssemblyRegion,
        projection: Option<Vec<AssemblyRead>>,
    ) -> HtsResult<Vec<AssemblyRead>> {
        drop(projection);
        self.correctAssemblyReads(env, region.readsSlice())
    }
}

impl<'a, 'j> PileupReadErrorCorrector<'a, 'j> {
    pub fn new(logOddsThreshold: f64, header: &'a JObject<'j>) -> Self {
        Self {
            logOddsThreshold,
            header,
            altQualBuffer: Vec::new(),
            digamma: DigammaCache::default(),
        }
    }

    /// Project the same corrected reads for ReadThreadingAssembler. Hard clipping
    /// is the caller's next step and must not affect the pileups used here.
    pub fn correctAssemblyReads(
        &mut self,
        env: &mut JNIEnv,
        originalReads: &[GlobalRef],
    ) -> HtsResult<Vec<AssemblyRead>> {
        let mut projection = Vec::new();
        self.correct(env, originalReads, Some(&mut projection))?;
        Ok(projection)
    }

    fn correct(
        &mut self,
        env: &mut JNIEnv,
        originalReads: &[GlobalRef],
        mut projection: Option<&mut Vec<AssemblyRead>>,
    ) -> HtsResult<Vec<GlobalRef>> {
        // correctionIndex and the JDK List positions both use signed ints.
        i32::try_from(originalReads.len())
            .map_err(|_| crate::kmer::invalid("Too many reads for a Java list"))?;
        if let Some(out) = projection.as_deref_mut() {
            out.reserve(originalReads.len());
        }
        env.with_local_frame(48, |env| -> HtsResult<_> {
            let mut reads = Vec::with_capacity(originalReads.len());
            for original in originalReads {
                let copy = invoke!(
                    env,
                    original.as_obj(),
                    "deepCopy",
                    "()Lhtsjdk/samtools/SAMRecord;",
                    &[]
                )
                .at_pending(env, site(39))?
                .l()?;
                let copy = env.auto_local(copy);
                reads.push(env.new_global_ref(&*copy)?);
            }
            let samples = crate::read_utils::sampleNamesFromHeader(env, self.header)
                .at_pending(env, site(41))?;
            if samples.is_empty() && !reads.is_empty() {
                return Err(crate::kmer::invalid("samples list must not be empty"));
            }
            let mut loci = LocusIteratorByState::withSamples(
                env,
                self.header,
                LocusIteratorByState::NO_DOWNSAMPLING,
                None,
                samples.into_iter().map(Some).collect(),
            )?;
            loci.setIncludeDeletions(false);
            loci.setIncludeNs(false);

            // SAMRecordToGATKReadAdapter delegates hashCode/equals to SAMRecord.
            // Keep the JDK HashMap and its key order. Each value indexes a Rust
            // list of edits; all lists are empty until toMap has completed.
            let map = env.new_object("java/util/HashMap", "()V", &[])?;
            let mut potentialCorrections = vec![Vec::<Edit>::new(); reads.len()];
            for (i, record) in reads.iter().enumerate() {
                env.with_local_frame(32, |env| -> HtsResult<()> {
                    let index = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[(i as i32).into()],
                        )?
                        .l()?;
                    let old = invoke!(
                        env,
                        &map,
                        "putIfAbsent",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[record.as_obj().into(), (&index).into()]
                    )?
                    .l()?;
                    if !old.is_null() {
                        let key = crate::gatk_read::commonToString(env, record.as_obj())?;
                        let message = crate::logging_utils::format(
                            env,
                            "Duplicate key %s (attempted merging values [] and [])",
                            &[&key],
                        )?;
                        return Err(Failure(
                            3,
                            format!("java.lang.IllegalStateException: {message}"),
                        ));
                    }
                    Ok(())
                })
                .at_pending(env, site(43))?;
            }
            if reads.is_empty() {
                return Ok(reads);
            }
            let methods = env.with_local_frame(48, Methods::new)?;
            let header = self.header;
            // Bound methods outlive individual pileup JNI frames only. They
            // are released on error or as soon as traversal finishes.
            let mut math = mutect2_engine::PileupMath::new();
            // LIBS owns the projection while traversing. Retain its Rc by
            // input index, not sample traversal order, for the assembly path.
            let mut retained = projection.as_ref().map(|_| vec![None; reads.len()]);
            let mut mateStarts =
                Vec::with_capacity(if projection.is_some() { reads.len() } else { 0 });
            let mut retain = |read: &Rc<LocusRead>| {
                if let Some(slots) = retained.as_mut() {
                    slots[read.correctionIndex as usize] = Some(Rc::clone(read));
                }
            };
            let mut apply = |env: &mut JNIEnv, _: &str, _: i32, pileup: &ReadPileup<LocusRead>| {
                self.collectCorrections(
                    env,
                    pileup,
                    &reads,
                    &map,
                    &mut potentialCorrections,
                    &mut math,
                )
            };
            for (i, record) in reads.iter().enumerate() {
                let read = env.with_local_frame(48, |env| -> HtsResult<_> {
                    let obj = env.new_local_ref(record)?;
                    let mut data = ReadData::new(env, &methods, obj)?;
                    let Some(mut read) = LocusRead::fromRecord::<true>(&mut data, header)? else {
                        return Ok(None);
                    };
                    if projection.is_some() {
                        let mateStart = if data.flags() & 9 == 1 {
                            invoke!(data.env, &data.obj, "getMateAlignmentStart", "()I", &[])?
                                .i()?
                        } else {
                            0
                        };
                        mateStarts.push(mateStart);
                    }
                    read.correctionIndex = i as i32;
                    Ok(Some(read))
                })?;
                let Some(read) = read else {
                    // This LIBS is unbounded. A null contig is encountered
                    // only once earlier active states have been exhausted.
                    loci.finish(env, &mut apply)?;
                    return Err(loci.missingContig());
                };
                loci.pushLocusReadUntilWith(env, read, i32::MAX, &mut apply, &mut retain)?;
            }
            loci.finishWith(env, &mut apply, &mut retain)?;
            drop(math);
            if let (Some(slots), Some(out)) = (retained, projection.as_deref_mut()) {
                // Unbounded NO_DOWNSAMPLING delivers every submitted read to
                // its state machine before finish returns, including empty reads.
                for (slot, mateStart) in slots.into_iter().zip(mateStarts) {
                    let read = slot.ok_or_else(|| {
                        Failure(3, "Missing read after unbounded pileup traversal".into())
                    })?;
                    let mut read = Rc::unwrap_or_clone(read);
                    read.correctionIndex = -1;
                    out.push(AssemblyRead { read, mateStart });
                }
            }

            // No hash lookup follows the first mutation of any record key.
            let entries = invoke!(env, &map, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
            let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    let entry = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    let record =
                        invoke!(env, &entry, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
                    let slot =
                        invoke!(env, &entry, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
                    let i = invoke!(env, &slot, "intValue", "()I", &[])?.i()? as usize;
                    let projected = projection.as_deref_mut().map(|p| &mut p[i]);
                    applyCorrections(env, &record, &potentialCorrections[i], projected)
                })?;
            }
            Ok(reads)
        })
    }

    fn collectCorrections(
        &mut self,
        env: &mut JNIEnv,
        pileup: &ReadPileup<LocusRead>,
        reads: &[GlobalRef],
        map: &JObject,
        potentialCorrections: &mut [Vec<Edit>],
        math: &mut mutect2_engine::PileupMath,
    ) -> HtsResult<()> {
        let mut counter = Counter::new();
        for pe in pileup.elements() {
            counter.addByte(pe.getBase().map_err(bounds)?);
        }
        // ImmutableEnumSet streams A,C,G,T in declaration order. Stream.max
        // keeps the first maximum, even if all four standard counts are zero.
        let mut plurality = None;
        let mut maximum = -1;
        for base in Nucleotide::STANDARD_BASES {
            let count = counter.get(Some(base)).map_err(crate::kmer::invalid)?;
            if count > maximum {
                plurality = Some(base);
                maximum = count;
            }
        }
        let Some(base) = plurality else { return Ok(()) };
        let reference = base.encodeAsByte();
        self.altQualBuffer.clear();
        let mut refCount = 0_i32;
        for pe in pileup.elements() {
            if pe.getBase().map_err(bounds)? == reference {
                refCount = refCount.wrapping_add(1);
            } else {
                self.altQualBuffer.push(pe.getQual().map_err(bounds)?);
            }
        }
        let logOdds = mutect2_engine::logLikelihoodRatioCached(
            env, &mut self.digamma, math, refCount, &self.altQualBuffer,
        ).at_pending(env, Site::new(
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PileupReadErrorCorrector",
            "lambda$correctReads$3", "PileupReadErrorCorrector.java", 68,
        ))?;
        if logOdds < self.logOddsThreshold {
            for pe in pileup.elements() {
                if pe.getBase().map_err(bounds)? != reference
                    && !(pe.isDeletion()
                        || pe.isBeforeInsertion().map_err(bounds)?
                        || pe.isAfterDeletionEnd().map_err(bounds)?
                        || pe.isBeforeDeletionStart().map_err(bounds)?
                        || pe.isAfterInsertion().map_err(bounds)?
                        || pe.isAfterSoftClip().map_err(bounds)?)
                {
                    let record = &reads[pe.getRead().correctionIndex as usize];
                    let slot = invoke!(
                        env,
                        map,
                        "get",
                        "(Ljava/lang/Object;)Ljava/lang/Object;",
                        &[record.as_obj().into()]
                    )?
                    .l()?;
                    let slot = env.auto_local(slot);
                    let i = invoke!(env, &slot, "intValue", "()I", &[])?.i()? as usize;
                    potentialCorrections[i].push((pe.getOffset(), reference));
                }
            }
        }
        Ok(())
    }
}

fn applyCorrections(
    env: &mut JNIEnv,
    record: &JObject,
    edits: &[Edit],
    mut projection: Option<&mut AssemblyRead>,
) -> HtsResult<()> {
    let bases = invoke!(env, record, "getReadBases", "()[B", &[])?.l()?;
    let bases = if bases.is_null() {
        env.new_byte_array(0)?
    } else {
        JByteArray::from(bases)
    };
    let _length = env.get_array_length(&bases)?;
    let quals = invoke!(env, record, "getBaseQualities", "()[B", &[])?.l()?;
    let quals = if quals.is_null() {
        env.new_byte_array(0)?
    } else {
        JByteArray::from(quals)
    };

    // The two loop bounds differ in the original. In particular, a group of
    // exactly three edits is considered by the trailing loop only.
    let size = edits.len();
    let mut firstEdit = 0;
    let mut n = 0;
    while n + INDEL_MISMATCHES < size && edits[n + INDEL_MISMATCHES - 1].0 - edits[n].0 < INDEL_SPAN
    {
        firstEdit = n + INDEL_MISMATCHES;
        n += 1;
    }
    let mut end = size;
    n = size;
    while n >= INDEL_MISMATCHES && edits[n - 1].0 - edits[n - INDEL_MISMATCHES].0 < INDEL_SPAN {
        end = n - INDEL_MISMATCHES;
        n -= 1;
    }
    for &(offset, base) in edits.iter().take(end).skip(firstEdit) {
        env.set_byte_array_region(&bases, offset, &[base as i8])?;
        env.set_byte_array_region(&quals, offset, &[GOOD_QUAL])?;
        if let Some(projected) = projection.as_deref_mut() {
            projected.read.bases[offset as usize] = base;
            projected.read.quals[offset as usize] = GOOD_QUAL as u8;
        }
    }
    Ok(())
}
