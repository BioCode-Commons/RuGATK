//! Reference-guided restoration of long homopolymers in assembled haplotypes.
#![allow(non_snake_case)]
use crate::{
    assembly_result::SharedHaplotype,
    assembly_result_set::AssemblyResultSet,
    cigar_utils::operation,
    haplotype::Haplotype,
    haplotype_event::invalid,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    smith_waterman::{Operator, OverhangStrategy, Parameters},
    smith_waterman_aligner::{alignAssembly, SmithWatermanAligner},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};
use std::{borrow::Cow, cell::RefCell, collections::HashMap, rc::Rc};

#[derive(Clone)]
pub struct LongHomopolymerHaplotypeCollapsingEngine {
    hmerSizeThreshold: i32,
    partialMode: bool,
    fullRef: Rc<[u8]>,
    refLoc: SimpleInterval,
    logger: GlobalRef,
    debug: bool,
    alignmentParameters: Parameters,
}

struct UncollapseResult {
    bases: Vec<u8>,
    offset: i32,
    collapsed: bool,
}

fn log(env: &mut JNIEnv, logger: &JObject, level: &str, msg: &str) -> HtsResult<()> {
    let text = env.auto_local(env.new_string(msg)?);
    env.call_method(logger, level, "(Ljava/lang/String;)V", &[(&*text).into()])?;
    Ok(())
}

fn logBases(env: &mut JNIEnv, logger: &JObject, level: &str, bases: &[u8]) -> HtsResult<()> {
    env.with_local_frame(6, |env| {
        let bytes = env.byte_array_from_slice(bases)?;
        let text = env.new_object("java/lang/String", "([B)V", &[(&bytes).into()])?;
        env.call_method(logger, level, "(Ljava/lang/String;)V", &[(&text).into()])?;
        Ok(())
    })
}

fn reverseComplement(env: &mut JNIEnv, bases: &[u8]) -> HtsResult<Vec<u8>> {
    env.with_local_frame(6, |env| {
        let data = env.byte_array_from_slice(bases)?;
        env.call_static_method(
            "htsjdk/samtools/util/SequenceUtil",
            "reverseComplement",
            "([B)V",
            &[(&data).into()],
        )?;
        Ok(env.convert_byte_array(&data)?)
    })
}

// The normal case is a subrange. Defer exceptional ranges and right padding
// to the JDK so that Arrays.copyOfRange retains its original behavior.
fn copyOfRange<'a>(
    env: &mut JNIEnv,
    bases: &'a [u8],
    from: i32,
    to: i32,
) -> HtsResult<Cow<'a, [u8]>> {
    if let Some(slice) = bases.get(from as usize..to as usize) {
        return Ok(Cow::Borrowed(slice));
    }
    env.with_local_frame(8, |env| {
        let data = env.byte_array_from_slice(bases)?;
        let out = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([BII)[B",
                &[(&data).into(), from.into(), to.into()],
            )?
            .l()?;
        Ok(Cow::Owned(env.convert_byte_array(JByteArray::from(out))?))
    })
}

impl LongHomopolymerHaplotypeCollapsingEngine {
    // The caller retains the selected SW engine and lends it for each pass.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        env: &mut JNIEnv,
        hmerSizeThreshold: i32,
        partialMode: bool,
        fullRef: Rc<[u8]>,
        refLoc: &SimpleInterval,
        logger: &JObject,
        debug: bool,
        alignmentParameters: Parameters,
    ) -> HtsResult<Self> {
        if debug {
            log(env, logger, "info", &format!(
                "LongHomopolymerHaplotypeCollapsingEngine: >{hmerSizeThreshold}hmer, refLoc: {refLoc} fullRef:"
            ))?;
            logBases(env, logger, "info", &fullRef)?;
        }
        Ok(Self {
            hmerSizeThreshold,
            partialMode,
            fullRef,
            refLoc: refLoc.clone(),
            logger: env.new_global_ref(logger)?,
            debug,
            alignmentParameters,
        })
    }

    pub fn needsCollapsing(
        env: &mut JNIEnv,
        bases: &[u8],
        hmerSizeThreshold: i32,
        logger: &JObject,
    ) -> HtsResult<bool> {
        let debug = invoke!(env, logger, "isDebugEnabled", "()Z", &[])?.z()?;
        if debug {
            log(
                env,
                logger,
                "debug",
                &format!("checking for >{hmerSizeThreshold}hmer in:"),
            )?;
            logBases(env, logger, "debug", bases)?;
        }
        let mut lastBase = 0;
        let mut baseSameCount = 0i32;
        for &base in bases {
            if base == lastBase {
                baseSameCount += 1;
                if baseSameCount >= hmerSizeThreshold {
                    if debug {
                        log(
                            env,
                            logger,
                            "debug",
                            &format!(
                                "will collapse. found a stable sequence of at least {} of {}",
                                baseSameCount.wrapping_add(1),
                                char::from(base)
                            ),
                        )?;
                    }
                    return Ok(true);
                }
            } else {
                lastBase = base;
                baseSameCount = 0;
            }
        }
        if debug {
            log(env, logger, "debug", "will not collapse")?;
        }
        Ok(false)
    }

    /// Both key and members index the original slice. Keep LinkedHashMap order.
    pub fn identicalBySequence(
        haplotypes: &[SharedHaplotype],
    ) -> HtsResult<Vec<(usize, Vec<usize>)>> {
        let borrowed: Vec<_> = haplotypes.iter().map(|h| h.borrow()).collect();
        let mut bySequence = HashMap::new();
        let mut result = Vec::<(usize, Vec<usize>)>::new();
        for (i, h) in borrowed.iter().enumerate() {
            let group = *bySequence.entry(h.getBases()).or_insert_with(|| {
                result.push((i, Vec::new()));
                result.len() - 1
            });
            result[group].1.push(i);
        }
        let reference = borrowed
            .iter()
            .position(|h| h.isReference())
            .ok_or_else(|| invalid("Reference haplotype missing from the list of alleles"))?;
        let group = bySequence[borrowed[reference].getBases()];
        if !borrowed[result[group].0].equals(&borrowed[reference]) {
            // put(ref, members) then remove(oldKey) moves the group to the end.
            let (_, members) = result.remove(group);
            result.push((reference, members));
        }
        Ok(result)
    }

    pub fn uncollapseHmersInHaplotypes(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        limitToHmerSizeThreshold: bool,
        refBasesArg: Option<&[u8]>,
        mut aligner: Option<&mut SmithWatermanAligner>,
    ) -> HtsResult<Vec<SharedHaplotype>> {
        let mut refMap = HashMap::new();
        let mut alignmentStartHapwrtRef = 0;
        let mut inferred = None;
        for hap in haplotypes {
            let h = hap.borrow();
            if h.isReference() {
                if refBasesArg.is_none() && inferred.is_none() {
                    inferred = Some(hap);
                    alignmentStartHapwrtRef = h.getAlignmentStartHapwrtRef();
                }
            } else {
                let loc = Self::location(&h)?;
                if let std::collections::hash_map::Entry::Vacant(slot) = refMap.entry(loc.clone()) {
                    slot.insert(self.uncollapsedPartialRef(env, loc)?);
                }
            }
        }

        let mut result = Vec::with_capacity(haplotypes.len());
        for hap in haplotypes {
            let aligned = self.uncollapseSingleHaplotype(
                env,
                hap,
                limitToHmerSizeThreshold,
                &refMap,
                aligner.as_deref_mut(),
            )?;
            aligned.borrow_mut().setUniquenessValue(result.len() as i32);
            result.push(aligned);
        }

        let inferred = inferred.map(|h| h.borrow());
        if let Some(reference) = refBasesArg.or_else(|| inferred.as_ref().map(|h| h.getBases())) {
            for hap in &result {
                if !hap.borrow().isReference() {
                    let mut h = hap.borrow_mut();
                    let alignment = alignAssembly(
                        env,
                        aligner.as_deref_mut(),
                        reference,
                        h.getBases(),
                        self.alignmentParameters,
                        OverhangStrategy::Indel,
                    )?;
                    let cigar: Vec<_> = alignment
                        .cigar
                        .iter()
                        .map(|c| {
                            let op = match c.operator {
                                Operator::Match => b'M',
                                Operator::Insertion => b'I',
                                Operator::Deletion => b'D',
                                Operator::SoftClip => b'S',
                            };
                            operation(op, c.length as i32)
                        })
                        .collect();
                    h.setCigar(&cigar)?;
                    h.setAlignmentStartHapwrtRef(
                        alignment
                            .alignment_offset
                            .wrapping_add(alignmentStartHapwrtRef),
                    );
                }
            }
        }
        Ok(result)
    }

    fn location(h: &Haplotype) -> HtsResult<&SimpleInterval> {
        h.getGenomeLocation().ok_or_else(|| Failure(
            3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Locatable.getStart()\" because \"ucLoc\" is null".into(),
        ))
    }

    fn uncollapseSingleHaplotype(
        &self,
        env: &mut JNIEnv,
        hap: &SharedHaplotype,
        limitToHmerSizeThreshold: bool,
        refMap: &HashMap<SimpleInterval, Vec<u8>>,
        mut aligner: Option<&mut SmithWatermanAligner>,
    ) -> HtsResult<SharedHaplotype> {
        let h = hap.borrow();
        if h.isReference() {
            return Ok(hap.clone());
        }
        let loc = Self::location(&h)?;
        // The first pass populated every non-reference interval before alignment.
        let reference = &refMap[loc];
        let fwd =
            self.uncollapseByRef(env, h.getBases(), reference, false, aligner.as_deref_mut())?;
        let rev = self.uncollapseByRef(env, h.getBases(), reference, true, aligner)?;
        let mut result = if rev.bases.len() > fwd.bases.len() {
            rev
        } else {
            fwd
        };
        if limitToHmerSizeThreshold {
            result.bases = self.collapseBases(&result.bases);
        }
        let mut aligned = Haplotype::new(env, &result.bases, h.isReference())?;
        aligned.setScore(h.getScore());
        aligned.setGenomeLocation(loc.clone());
        aligned.shareEventMap(&h);
        aligned.setAlignmentStartHapwrtRef(result.offset);
        aligned.setCollapsed(result.collapsed);
        Ok(Rc::new(RefCell::new(aligned)))
    }

    fn collapseBases(&self, fullBases: &[u8]) -> Vec<u8> {
        let mut collapsed = Vec::with_capacity(fullBases.len());
        let mut firstHomopolymer = true;
        let mut lastBase = 0;
        let mut baseSameCount = 0i32;
        for &base in fullBases {
            if lastBase == base {
                baseSameCount += 1;
                if !firstHomopolymer && baseSameCount >= self.hmerSizeThreshold {
                    continue;
                }
            } else {
                if lastBase != 0 {
                    firstHomopolymer = false;
                }
                lastBase = base;
                baseSameCount = 0;
            }
            collapsed.push(base);
        }
        collapsed
    }

    fn uncollapsedPartialRef(
        &self,
        env: &mut JNIEnv,
        ucLoc: &SimpleInterval,
    ) -> HtsResult<Vec<u8>> {
        let offset = ucLoc.getStart().wrapping_sub(self.refLoc.getStart());
        let size = ucLoc.size();
        let bases =
            copyOfRange(env, &self.fullRef, offset, offset.wrapping_add(size))?.into_owned();
        if self.debug {
            log(
                env,
                self.logger.as_obj(),
                "info",
                &format!("uncollapsedPartialRef: cOfs: {offset}, size: {size}, bases:"),
            )?;
            logBases(env, self.logger.as_obj(), "info", &bases)?;
        }
        Ok(bases)
    }

    fn uncollapseByRef(
        &self,
        env: &mut JNIEnv,
        basesArg: &[u8],
        refArg: &[u8],
        rev: bool,
        aligner: Option<&mut SmithWatermanAligner>,
    ) -> HtsResult<UncollapseResult> {
        let logger = self.logger.as_obj();
        if self.debug {
            log(env, logger, "info", "bases, ref, finalResult:")?;
            logBases(env, logger, "info", basesArg)?;
            logBases(env, logger, "info", refArg)?;
        }
        let (basesRev, refRev);
        let (bases, reference) = if rev {
            basesRev = reverseComplement(env, basesArg)?;
            refRev = reverseComplement(env, refArg)?;
            (basesRev.as_slice(), refRev.as_slice())
        } else {
            (basesArg, refArg)
        };

        let alignment = alignAssembly(
            env,
            aligner,
            reference,
            bases,
            self.alignmentParameters,
            OverhangStrategy::Indel,
        )?;
        if self.debug {
            log(
                env,
                logger,
                "info",
                &format!(
                    "alignment.offset: {}, cigar: {}",
                    alignment.alignment_offset,
                    alignment.cigar_string()
                ),
            )?;
        }
        let mut resultLength = bases.len() as i32;
        for c in &alignment.cigar {
            if c.operator == Operator::Deletion {
                resultLength = resultLength.wrapping_add(c.length as i32);
            }
        }
        let mut result = Vec::with_capacity(usize::try_from(resultLength).map_err(|_| {
            Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {resultLength}"),
            )
        })?);
        let mut basesOfs = alignment.alignment_offset;
        let mut refOfs = 0i32;
        let mut collapsed = false;
        let threshold = self.hmerSizeThreshold;
        for c in &alignment.cigar {
            let len = c.length as i32;
            let end = refOfs.wrapping_add(len);
            // All non-deletion operators returned by SW consume read bases.
            if c.operator != Operator::Deletion {
                let to = basesOfs.wrapping_add(len);
                let source = bases.get(basesOfs as usize..to as usize).ok_or_else(|| {
                    Failure(3, format!(
                        "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last source index {to} out of bounds for byte[{}]",
                        bases.len()
                    ))
                })?;
                result.extend_from_slice(source);
                basesOfs = to;
            } else {
                let fwd = copyOfRange(
                    env,
                    bases,
                    basesOfs,
                    basesOfs.wrapping_add(threshold).min(bases.len() as i32),
                )?;
                let back = copyOfRange(
                    env,
                    bases,
                    basesOfs.wrapping_sub(threshold).max(0),
                    basesOfs,
                )?;
                let test = threshold.wrapping_sub(1);
                if Self::needsCollapsing(env, &fwd, test, logger)?
                    || Self::needsCollapsing(env, &back, test, logger)?
                {
                    let deleted = reference.get(refOfs as usize..end as usize)
                        .filter(|s| !s.is_empty())
                        .ok_or_else(|| Failure(3, format!(
                            "java.lang.ArrayIndexOutOfBoundsException: Index {refOfs} out of bounds for length {}",
                            reference.len()
                        )))?;
                    let left = deleted[0];
                    let right = deleted[deleted.len() - 1];
                    if self.onHomoPolymer(
                        reference,
                        refOfs.wrapping_sub(threshold),
                        left,
                        threshold,
                    ) {
                        for &base in deleted {
                            if self.partialMode && base != left {
                                break;
                            }
                            result.push(left);
                        }
                        collapsed = true;
                    } else if self.onHomoPolymer(reference, end, right, threshold) {
                        for &base in deleted.iter().rev() {
                            if self.partialMode && base != right {
                                break;
                            }
                            result.push(right);
                        }
                        collapsed = true;
                    }
                }
            }
            if matches!(c.operator, Operator::Match | Operator::Deletion) {
                refOfs = end;
            }
        }
        if rev {
            result = reverseComplement(env, &result)?;
        }
        if self.debug {
            logBases(env, logger, "info", &result)?;
        }
        Ok(UncollapseResult {
            bases: result,
            offset: alignment.alignment_offset,
            collapsed,
        })
    }

    fn onHomoPolymer(&self, bases: &[u8], ofs: i32, base: u8, length: i32) -> bool {
        (0..self.hmerSizeThreshold)
            .any(|tick| Self::sameBase(bases, ofs.wrapping_add(tick), base, length))
    }

    fn sameBase(bases: &[u8], ofs: i32, base: u8, length: i32) -> bool {
        // The original catches out-of-bounds probes at either end of the reference.
        bases
            .get(ofs as usize..ofs.wrapping_add(length) as usize)
            .is_some_and(|s| s.iter().all(|&b| b == base))
    }

    pub fn replaceAllHaplotypes(
        &self,
        assemblyResultSet: &mut AssemblyResultSet,
        list: &[SharedHaplotype],
    ) -> HtsResult<()> {
        // Unlike AssemblyResultSet.replaceAllHaplotypes, this method does
        // not set variationPresent explicitly for each alternate allele.
        assemblyResultSet.clearHaplotypes();
        for h in list {
            assemblyResultSet.add(h.clone())?;
        }
        Ok(())
    }
}
