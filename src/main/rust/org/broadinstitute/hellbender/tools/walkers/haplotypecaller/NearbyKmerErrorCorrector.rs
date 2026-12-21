//! K-mer error correction for local assembly. Reads are counted only when
//! addReadsToKmers is requested, independently of the collection being corrected.
#![allow(non_snake_case)]
use crate::{
    base_utils::isRegularBase,
    command_line_program::toolInfo,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    kmer::{bounds, invalid, Kmer},
    kmer_counter::{get, newMap, put, CountedKmer, KMerCounter},
    pairhmm_input_score_imputator::PairHMMReadAdapter,
    read_error_corrector::ReadErrorCorrector,
    reference_types::{Failure, HtsResult},
    utils::nonNull,
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};
use std::{borrow::Cow, rc::Rc};

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.NearbyKmerErrorCorrector";
const MAX_MISMATCHES_TO_CORRECT: i32 = 2;
const QUALITY_OF_CORRECTED_BASES: i8 = 30;
const MAX_OBSERVATIONS_FOR_KMER_TO_BE_CORRECTABLE: i32 = 1;
const TRIM_LOW_QUAL_TAILS: bool = false;
const DONT_CORRECT_IN_LONG_HOMOPOLYMERS: bool = false;
const MAX_HOMOPOLYMER_THRESHOLD: i32 = 12;
const MAX_REASONABLE_Q_SCORE: i8 = 60;
type Differences = (Vec<i32>, Vec<u8>);

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "NearbyKmerErrorCorrector.java", line)
}
fn validation(message: String, line: i32) -> Failure {
    invalid(message).at_runtime(&[
        Site::new(
            "org.broadinstitute.hellbender.utils.Utils",
            "validateArg",
            "Utils.java",
            804,
        ),
        site("<init>", line),
    ])
}

#[derive(Default)]
pub struct ReadErrorCorrectionStats {
    pub numReadsCorrected: i32,
    pub numReadsUncorrected: i32,
    pub numBasesCorrected: i32,
    pub numSolidKmers: i32,
    pub numUncorrectableKmers: i32,
    pub numCorrectedKmers: i32,
}

pub struct NearbyKmerErrorCorrector {
    countsByKMer: KMerCounter,
    kmerCorrectionMap: GlobalRef,
    kmerDifferingBases: GlobalRef,
    differences: Vec<Differences>,
    kmerLength: i32,
    debug: bool,
    trimLowQualityBases: bool,
    minTailQuality: i8,
    maxMismatchesToCorrect: i32,
    qualityOfCorrectedBases: i8,
    maxObservationsForKmerToBeCorrectable: i32,
    maxHomopolymerLengthInRegion: i32,
    minObservationsForKmerToBeSolid: i32,
    readErrorCorrectionStats: ReadErrorCorrectionStats,
}

impl NearbyKmerErrorCorrector {
    pub fn new(
        env: &mut JNIEnv,
        kmerLength: i32,
        minTailQuality: i8,
        minObservationsForKmerToBeSolid: i32,
        debug: bool,
        fullReferenceWithPadding: &[u8],
    ) -> HtsResult<Self> {
        Self::withOptions(
            env,
            kmerLength,
            MAX_MISMATCHES_TO_CORRECT,
            MAX_OBSERVATIONS_FOR_KMER_TO_BE_CORRECTABLE,
            QUALITY_OF_CORRECTED_BASES,
            minObservationsForKmerToBeSolid,
            TRIM_LOW_QUAL_TAILS,
            minTailQuality,
            debug,
            fullReferenceWithPadding,
        )
        .at(env, site("<init>", 127))
    }

    #[allow(clippy::too_many_arguments)]
    pub fn withOptions(
        env: &mut JNIEnv,
        kmerLength: i32,
        maxMismatchesToCorrect: i32,
        maxObservationsForKmerToBeCorrectable: i32,
        qualityOfCorrectedBases: i8,
        minObservationsForKmerToBeSolid: i32,
        trimLowQualityBases: bool,
        minTailQuality: i8,
        debug: bool,
        fullReferenceWithPadding: &[u8],
    ) -> HtsResult<Self> {
        let kmerCorrectionMap = newMap(env)?;
        let kmerDifferingBases = newMap(env)?;
        if kmerLength <= 0 {
            return Err(validation(
                format!("kmerLength must be > 0 but got {kmerLength}"),
                100,
            ));
        }
        if maxMismatchesToCorrect <= 0 {
            return Err(validation(
                format!("maxMismatchesToCorrect must be >= 1 but got {maxMismatchesToCorrect}"),
                101,
            ));
        }
        if !(2..=MAX_REASONABLE_Q_SCORE).contains(&qualityOfCorrectedBases) {
            return Err(validation(format!("qualityOfCorrectedBases must be >= 2 and <= MAX_REASONABLE_Q_SCORE but got {qualityOfCorrectedBases}"), 102));
        }
        Ok(Self {
            countsByKMer: KMerCounter::new(env, kmerLength)?,
            kmerCorrectionMap,
            kmerDifferingBases,
            differences: Vec::new(),
            kmerLength,
            maxMismatchesToCorrect,
            maxObservationsForKmerToBeCorrectable,
            qualityOfCorrectedBases,
            minObservationsForKmerToBeSolid,
            trimLowQualityBases,
            minTailQuality,
            debug,
            maxHomopolymerLengthInRegion: Self::computeMaxHLen(fullReferenceWithPadding),
            readErrorCorrectionStats: ReadErrorCorrectionStats::default(),
        })
    }

    pub fn countsByKMer(&self) -> &KMerCounter {
        &self.countsByKMer
    }
    pub fn readErrorCorrectionStats(&self) -> &ReadErrorCorrectionStats {
        &self.readErrorCorrectionStats
    }

    fn skipRegion(&self) -> bool {
        DONT_CORRECT_IN_LONG_HOMOPOLYMERS
            && self.maxHomopolymerLengthInRegion > MAX_HOMOPOLYMER_THRESHOLD
    }

    pub fn addReadKmers(&mut self, env: &mut JNIEnv, read: &GlobalRef) -> HtsResult<()> {
        nonNull(read.as_obj())?;
        if self.skipRegion() {
            return Ok(());
        }
        let readBases: Rc<[u8]> = getBases(env, read.as_obj())?.into();
        for offset in 0..=readBases.len() as i32 - self.kmerLength {
            self.countsByKMer.addKmer(
                env,
                Kmer::new(readBases.clone(), offset, self.kmerLength)?,
                1,
            )?;
        }
        Ok(())
    }

    pub fn addReadsToKmers(&mut self, env: &mut JNIEnv, reads: &[GlobalRef]) -> HtsResult<()> {
        for read in reads {
            self.addReadKmers(env, read)?;
        }
        if self.debug {
            for counted in self.countsByKMer.getCountedKmers(env)? {
                env.with_local_frame(24, |env| -> HtsResult<()> {
                    let kmer = counted.getKmer().toString(env)?;
                    let count = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[counted.getCount().into()],
                        )?
                        .l()?;
                    let message = crate::logging_utils::format(env, "%s\t%d\n", &[&kmer, &count])?;
                    toolInfo(env, OWNER, &message)
                })?;
            }
        }
        Ok(())
    }

    fn computeKmerCorrectionMap(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        // No insertion into counts during the loop: each inner scan observes
        // the same JDK iteration order, including ties at the minimum distance.
        let order = self.countsByKMer.getCountedKmers(env)?;
        self.differences.resize_with(order.len(), Default::default);
        let stats = &mut self.readErrorCorrectionStats;
        for stored in &order {
            let kmer = stored.getKmer();
            let i = self.countsByKMer.position(kmer).expect("counted kmer");
            let solid = stored.getCount() >= self.minObservationsForKmerToBeSolid;
            let (closest, diff) = if solid {
                (Some(i), Differences::default())
            } else if stored.getCount() <= self.maxObservationsForKmerToBeCorrectable {
                // Upstream always returns a Pair, even when its left member
                // is null. Such a kmer increments numCorrectedKmers as well.
                let (neighbor, diff) =
                    Self::findNearestNeighbor(kmer, &order, self.maxMismatchesToCorrect)?;
                (neighbor.and_then(|k| self.countsByKMer.position(k)), diff)
            } else {
                continue;
            };
            put(env, &self.kmerCorrectionMap, i, kmer.hashCode(), closest)?;
            put(env, &self.kmerDifferingBases, i, kmer.hashCode(), Some(i))?;
            self.differences[i] = diff;
            if solid {
                stats.numSolidKmers = stats.numSolidKmers.wrapping_add(1);
            } else {
                stats.numCorrectedKmers = stats.numCorrectedKmers.wrapping_add(1);
            }
        }
        Ok(())
    }

    fn findNearestNeighbor<'a>(
        kmer: &Kmer,
        order: &[&'a CountedKmer],
        maxDistance: i32,
    ) -> HtsResult<(Option<&'a Kmer>, Differences)> {
        if maxDistance < 1 {
            return Err(invalid("countsByKMer"));
        }
        let n = maxDistance.wrapping_add(1);
        if n < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {n}"),
            ));
        }
        let mut minimumDistance = i32::MAX;
        let mut closestKmer = None;
        let mut indices = vec![0; n as usize];
        let mut bases = vec![0; n as usize];
        let mut closest = (indices.clone(), bases.clone());
        for &stored in order {
            let candidate = stored.getKmer();
            if candidate == kmer {
                continue;
            }
            let distance =
                kmer.getDifferingPositions(candidate, maxDistance, &mut indices, &mut bases)?;
            if distance >= 0 && distance < minimumDistance {
                minimumDistance = distance;
                closestKmer = Some(candidate);
                // Preserve unused entries left by earlier candidates.
                closest.0.copy_from_slice(&indices);
                closest.1.copy_from_slice(&bases);
            }
        }
        Ok((closestKmer, closest))
    }

    fn computeMaxHLen(reference: &[u8]) -> i32 {
        let mut leftRun = 1_i32;
        for pair in reference.windows(2) {
            leftRun = if pair[0] == pair[1] {
                leftRun.wrapping_add(1)
            } else {
                1
            };
        }
        // The Java comparison occurs only after the loop.
        leftRun.max(1)
    }

    fn buildCorrectionMap(&self, env: &mut JNIEnv, bases: &Rc<[u8]>) -> HtsResult<CorrectionSet> {
        let mut set = CorrectionSet::new(bases.len() as i32)?;
        for offset in 0..=bases.len() as i32 - self.kmerLength {
            let kmer = Kmer::new(bases.clone(), offset, self.kmerLength)?;
            // Both maps are populated exclusively with keys from the counter.
            let Some(i) = self.countsByKMer.position(&kmer) else {
                continue;
            };
            let Some(target) = get(env, &self.kmerCorrectionMap, i, kmer.hashCode())? else {
                continue;
            };
            if target != i {
                let index = get(env, &self.kmerDifferingBases, i, kmer.hashCode())?
                    .expect("correction and differences are inserted together");
                let (positions, values) = &self.differences[index];
                for (&pos, &base) in positions.iter().zip(values) {
                    set.add(offset.wrapping_add(pos), base)?;
                }
            }
        }
        Ok(set)
    }

    fn correctRead<'a>(
        &mut self,
        env: &mut JNIEnv,
        input: &'a GlobalRef,
    ) -> HtsResult<Cow<'a, GlobalRef>> {
        nonNull(input.as_obj())?;
        let mut bases: Rc<[u8]> = getBases(env, input.as_obj())?.into();
        let mut quals = getBaseQualities(env, input.as_obj())?;
        let mut corrections = self.buildCorrectionMap(env, &bases)?;
        let mut corrected = false;
        let stats = &mut self.readErrorCorrectionStats;
        for offset in 0..bases.len() {
            if let Some(base) = corrections.getConsensusCorrection(offset as i32)? {
                if base != bases[offset] {
                    Rc::make_mut(&mut bases)[offset] = base;
                    if offset >= quals.len() {
                        return Err(bounds(offset as i32, quals.len())
                            .at_runtime(&[site("correctRead", 200)]));
                    }
                    quals[offset] = self.qualityOfCorrectedBases as u8;
                    corrected = true;
                }
            }
            // The original counter advances for every examined base.
            stats.numBasesCorrected = stats.numBasesCorrected.wrapping_add(1);
        }
        if !corrected {
            stats.numReadsUncorrected = stats.numReadsUncorrected.wrapping_add(1);
            return Ok(Cow::Borrowed(input));
        }
        stats.numReadsCorrected = stats.numReadsCorrected.wrapping_add(1);
        let copy = invoke!(
            env,
            input.as_obj(),
            "deepCopy",
            "()Lhtsjdk/samtools/SAMRecord;",
            &[]
        )?
        .l()?;
        if let Some(q) = quals.iter().map(|&q| q as i8).find(|&q| q < 0) {
            return Err(
                invalid(format!("Base quality score {q} is invalid")).at_runtime(&[
                    Site::new(
                        "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter",
                        "setBaseQualities",
                        "SAMRecordToGATKReadAdapter.java",
                        317,
                    ),
                    site("correctRead", 218),
                ]),
            );
        }
        let quals = env.byte_array_from_slice(&quals)?;
        invoke!(env, &copy, "setBaseQualities", "([B)V", &[(&quals).into()])?;
        let bases = env.byte_array_from_slice(&bases)?;
        invoke!(env, &copy, "setReadBases", "([B)V", &[(&bases).into()])?;
        let group = invoke!(
            env,
            input.as_obj(),
            "getAttribute",
            "(S)Ljava/lang/Object;",
            &[i16::from_le_bytes(*b"RG").into()]
        )?
        .l()?;
        if !group.is_null() && !env.is_instance_of(&group, "java/lang/String")? {
            let class = env.find_class("java/lang/String")?;
            env.call_method(
                class,
                "cast",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&group).into()],
            )?;
        }
        let tag = env.new_string("RG")?;
        invoke!(
            env,
            &copy,
            "setAttribute",
            "(Ljava/lang/String;Ljava/lang/Object;)V",
            &[(&tag).into(), (&group).into()]
        )?;
        Ok(Cow::Owned(env.new_global_ref(copy)?))
    }
}

impl ReadErrorCorrector for NearbyKmerErrorCorrector {
    fn correctReads(&mut self, env: &mut JNIEnv, reads: &[GlobalRef]) -> HtsResult<Vec<GlobalRef>> {
        Ok(self.correctReadsBorrowed(env, reads)?.into_owned())
    }

    fn correctReadsForAssembly(
        &mut self,
        env: &mut JNIEnv,
        region: &crate::assembly_region::AssemblyRegion,
        projection: Option<Vec<crate::assembly_based_caller_utils::AssemblyRead>>,
    ) -> HtsResult<Vec<crate::assembly_based_caller_utils::AssemblyRead>> {
        let corrected = self.correctReadsBorrowed(env, region.readsSlice())?;
        match (projection, corrected) {
            (Some(reads), Cow::Borrowed(_)) => Ok(reads),
            (_, records) => crate::assembly_based_caller_utils::projectReads(env, region, &records),
        }
    }
}

impl NearbyKmerErrorCorrector {
    /// Borrow only when every input was returned in order without correction
    /// or trimming. The public ReadErrorCorrector still returns an owned list.
    fn correctReadsBorrowed<'a>(
        &mut self,
        env: &mut JNIEnv,
        reads: &'a [GlobalRef],
    ) -> HtsResult<Cow<'a, [GlobalRef]>> {
        if self.skipRegion() {
            return Ok(Cow::Borrowed(reads));
        }
        let mut result: Option<Vec<GlobalRef>> = None;
        self.computeKmerCorrectionMap(env)
            .at(env, site("correctReads", 158))?;
        let mut adapter = None;
        for (i, read) in reads.iter().enumerate() {
            let record = env.with_local_frame(64, |env| -> HtsResult<_> {
                let corrected = self
                    .correctRead(env, read)
                    .at(env, site("correctReads", 160))?;
                if self.trimLowQualityBases {
                    if adapter.is_none() {
                        adapter = Some(PairHMMReadAdapter::new(env)?);
                    }
                    hardClipLowQualEnds(
                        env,
                        adapter.as_ref().expect("read adapter"),
                        corrected,
                        self.minTailQuality,
                    )
                    .at(env, site("correctReads", 162))
                } else {
                    Ok(corrected)
                }
            })?;
            if let Some(out) = result.as_mut() {
                out.push(record.into_owned());
            } else if let Cow::Owned(replacement) = record {
                let mut out = Vec::with_capacity(reads.len());
                out.extend_from_slice(&reads[..i]);
                out.push(replacement);
                result = Some(out);
            }
        }
        if self.debug {
            let s = &self.readErrorCorrectionStats;
            for (label, count) in [
                ("corrected bases", s.numBasesCorrected),
                ("corrected reads", s.numReadsCorrected),
                ("skipped reads", s.numReadsUncorrected),
                ("solid kmers", s.numSolidKmers),
                ("corrected kmers", s.numCorrectedKmers),
                ("uncorrectable kmers", s.numUncorrectableKmers),
            ] {
                toolInfo(env, OWNER, &format!("Number of {label}:{count}"))?;
            }
        }
        Ok(match result {
            Some(out) => Cow::Owned(out),
            None => Cow::Borrowed(reads),
        })
    }
}

fn getBases(env: &mut JNIEnv, record: &JObject) -> HtsResult<Vec<u8>> {
    let array = invoke!(env, record, "getReadBases", "()[B", &[])?.l()?;
    if array.is_null() {
        return Ok(Vec::new());
    }
    let array = env.auto_local(JByteArray::from(array));
    Ok(env.convert_byte_array(&*array)?)
}

fn getBaseQualities(env: &mut JNIEnv, record: &JObject) -> HtsResult<Vec<u8>> {
    let array = invoke!(env, record, "getBaseQualities", "()[B", &[])?.l()?;
    if array.is_null() {
        return Ok(Vec::new());
    }
    let array = env.auto_local(JByteArray::from(array));
    Ok(env.convert_byte_array(&*array)?)
}

pub struct CorrectionSet {
    corrections: Vec<Vec<u8>>,
}
impl CorrectionSet {
    pub fn new(size: i32) -> HtsResult<Self> {
        if size < 0 {
            return Err(invalid(format!("Illegal Capacity: {size}")));
        }
        Ok(Self {
            corrections: vec![Vec::new(); size as usize],
        })
    }
    pub fn add(&mut self, offset: i32, base: u8) -> HtsResult<()> {
        let Some(list) = self.corrections.get_mut(offset as usize) else {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Bad entry into CorrectionSet: offset > size"
                    .into(),
            ));
        };
        if isRegularBase(base) {
            list.push(base);
        }
        Ok(())
    }
    pub fn get(&self, offset: i32) -> HtsResult<&[u8]> {
        self.corrections
            .get(offset as usize)
            .map(Vec::as_slice)
            .ok_or_else(|| invalid("Illegal call of CorrectionSet.get(): offset must be < size"))
    }
    pub fn getConsensusCorrection(&mut self, offset: i32) -> HtsResult<Option<u8>> {
        let list = self.corrections.get_mut(offset as usize).ok_or_else(|| {
            invalid("Illegal call of CorrectionSet.getConsensusCorrection(): offset must be < size")
        })?;
        let Some(last) = list.pop() else {
            return Ok(None);
        };
        Ok(list.iter().all(|&b| b == last).then_some(last))
    }
}

// ReadClipper.clipLowQualEnds on actual SAM records for the optional trimming
// constructor. Retain identity if no clipping was requested on either end.
fn hardClipLowQualEnds<'a>(
    env: &mut JNIEnv,
    adapter: &PairHMMReadAdapter,
    original: Cow<'a, GlobalRef>,
    lowQual: i8,
) -> HtsResult<Cow<'a, GlobalRef>> {
    use crate::clipping_op::applyRecordHardClip;
    let local = env.new_local_ref(original.as_obj())?;
    let mut read = adapter.read(env, local)?.0;
    let length = read.getLength()? as i32;
    if length == 0 {
        return Ok(original);
    }
    let quals = read.getBaseQualitiesNoCopy()?;
    let quality = |i: i32| {
        quals
            .get(i as usize)
            .map(|&q| q as i8)
            .ok_or_else(|| bounds(i, quals.len()))
    };
    let mut right = length;
    let mut left = 0;
    while right > 0 && quality(right - 1)? <= lowQual {
        right -= 1;
    }
    while left < length && quality(left)? <= lowQual {
        left += 1;
    }
    if left >= right {
        let empty = crate::read_utils::emptyRead(&mut read)?;
        return Ok(Cow::Owned(env.new_global_ref(empty)?));
    }
    if left == 0 && right == length {
        return Ok(original);
    }
    let mut cigar = read.getCigarElementsWith(|name, length| {
        let operator = if name == "EQ" {
            b'='
        } else {
            name.as_bytes()[0]
        };
        crate::cigar_utils::CigarElement {
            length,
            operator,
            consumes_read_bases: matches!(operator, b'M' | b'I' | b'S' | b'=' | b'X'),
            consumes_reference_bases: matches!(operator, b'M' | b'D' | b'N' | b'=' | b'X'),
        }
    })?;
    if right < length {
        let copy = applyRecordHardClip(adapter, &mut read, &mut cigar, right, length, true)?;
        read = adapter.read(env, copy)?.0;
    }
    let record = if left > 0 {
        applyRecordHardClip(adapter, &mut read, &mut cigar, 0, left, true)?
    } else {
        read.obj
    };
    Ok(Cow::Owned(env.new_global_ref(record)?))
}
