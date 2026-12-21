//! Flow-space probabilities and alignment over an HTSJDK SAMRecord.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::{
    flow_based_argument_collection::FlowBasedArgumentCollection,
    flow_based_key_codec::{baseArrayToKeyBytes, getFlowToBase, getKeyToBase},
    flow_based_read_utils::{self as flow, hasAttribute},
    gatk_exception::GATKException,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    logging_utils,
    math_utils::{self, Log10Methods},
    read_utils,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray, JIntArray, JObject, JShortArray, JString},
    JNIEnv,
};
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering};

pub const MAX_CLASS: i32 = 12;
pub const DEFAULT_FLOW_ORDER: &str = "TGCA";
pub const MAX_CLASS_READ_GROUP_TAG: &str = "mc";
pub const CLIPPING_TAG_NAME: &str = "tm";
pub const FLOW_MATRIX_TAG_NAME: &str = "tp";
pub const FLOW_MATRIX_T0_TAG_NAME: &str = "t0";
pub const FLOW_MATRiX_OLD_TAG_KR: &str = "kr";
pub const FLOW_MATRiX_OLD_TAG_TI: &str = "ti";
pub const FLOW_MATRiX_OLD_TAG_KH: &str = "kh";
pub const FLOW_MATRiX_OLD_TAG_KF: &str = "kf";
pub const FLOW_MATRiX_OLD_TAG_KD: &str = "kd";
pub const HARD_CLIPPED_TAGS: [&str; 7] = [
    FLOW_MATRIX_TAG_NAME,
    FLOW_MATRiX_OLD_TAG_KR,
    FLOW_MATRiX_OLD_TAG_TI,
    FLOW_MATRiX_OLD_TAG_KH,
    FLOW_MATRiX_OLD_TAG_KF,
    FLOW_MATRiX_OLD_TAG_KD,
    FLOW_MATRIX_T0_TAG_NAME,
];

const OWNER: &str = "org.broadinstitute.hellbender.utils.read.FlowBasedRead";
const MINIMAL_CALL_PROB: f64 = 0.1;
fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "FlowBasedRead.java", line)
}

static minimalReadLength: AtomicI32 = AtomicI32::new(10);
static warned: AtomicBool = AtomicBool::new(false);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    REFERENCE,
    SYNTHESIS,
}

pub struct FlowBasedRead {
    samRecord: GlobalRef,
    key: Vec<i32>,
    flow2base: Vec<i32>,
    maxHmer: i32,
    totalMinErrorProb: f64,
    perHmerMinErrorProb: f64,
    flowOrder: Vec<u8>,
    flowMatrix: Vec<Vec<f64>>,
    validKey: bool,
    direction: Direction,
    baseClipped: bool,
    trimLeftBase: i32,
    trimRightBase: i32,
    fbargs: FlowBasedArgumentCollection,
    readInsQuals: Option<Vec<u8>>,
    readDelQuals: Option<Vec<u8>>,
    overallGCP: Option<Vec<u8>>,
}

fn bounds(index: i32, len: usize) -> Failure {
    Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"))
}
fn at<T: Copy>(a: &[T], i: i32) -> HtsResult<T> {
    a.get(i as usize).copied().ok_or_else(|| bounds(i, a.len()))
}
fn nonnegative(size: i32) -> HtsResult<usize> {
    usize::try_from(size)
        .map_err(|_| Failure(3, format!("java.lang.NegativeArraySizeException: {size}")))
}
fn state(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {msg}"))
}
fn illegal(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}
fn maximum(env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
    Ok(env
        .call_static_method("java/lang/Math", "max", "(DD)D", &[a.into(), b.into()])?
        .d()?)
}

impl FlowBasedRead {
    pub fn asSAMRecord(&self) -> &JObject<'static> {
        self.samRecord.as_obj()
    }
    pub fn getReadInsQuals(&self) -> Option<&[u8]> {
        self.readInsQuals.as_deref()
    }
    pub fn setReadInsQuals(&mut self, value: Option<Vec<u8>>) {
        self.readInsQuals = value;
    }
    pub fn getReadDelQuals(&self) -> Option<&[u8]> {
        self.readDelQuals.as_deref()
    }
    pub fn setReadDelQuals(&mut self, value: Option<Vec<u8>>) {
        self.readDelQuals = value;
    }
    pub fn getOverallGCP(&self) -> Option<&[u8]> {
        self.overallGCP.as_deref()
    }
    pub fn setOverallGCP(&mut self, value: Option<Vec<u8>>) {
        self.overallGCP = value;
    }

    /// The GATKRead adapter's convertToSAMRecord(null) clears the same record's header.
    pub fn fromRead(
        env: &mut JNIEnv,
        record: &JObject,
        flowOrder: &str,
        maxHmer: i32,
        fbargs: &FlowBasedArgumentCollection,
    ) -> HtsResult<Self> {
        invoke!(
            env,
            record,
            "setHeaderStrict",
            "(Lhtsjdk/samtools/SAMFileHeader;)V",
            &[(&JObject::null()).into()]
        )?;
        Self::new(env, record, flowOrder, maxHmer, fbargs).at(env, site("<init>", 189))
    }

    pub fn new(
        env: &mut JNIEnv,
        samRecord: &JObject,
        flowOrder: &str,
        maxHmer: i32,
        fbargs: &FlowBasedArgumentCollection,
    ) -> HtsResult<Self> {
        env.with_local_frame(64, |env| {
            let tagged = flow::hasFlowTags(env, samRecord)?;
            // Utils.validate receives an eagerly evaluated String, including SAMRecord.toString().
            let description = JString::from(
                invoke!(env, samRecord, "toString", "()Ljava/lang/String;", &[])?.l()?,
            );
            if !tagged {
                let description: String = env.get_string(&description)?.into();
                return Err(state(format!(
                    "FlowBasedRead can only be used on flow reads. failing read: {description}"
                )));
            }
            let mut read = Self {
                samRecord: env.new_global_ref(samRecord)?,
                key: Vec::new(),
                flow2base: Vec::new(),
                maxHmer,
                totalMinErrorProb: 0.0,
                perHmerMinErrorProb: 0.0,
                flowOrder: Vec::new(),
                flowMatrix: Vec::new(),
                validKey: true,
                direction: Direction::SYNTHESIS,
                baseClipped: false,
                trimLeftBase: 0,
                trimRightBase: 0,
                fbargs: fbargs.clone(),
                readInsQuals: None,
                readDelQuals: None,
                overallGCP: None,
            };
            if hasAttribute(env, samRecord, FLOW_MATRIX_TAG_NAME)? {
                read.perHmerMinErrorProb = fbargs.fillingValue;
                read.totalMinErrorProb = fbargs.fillingValue;
                read.readFlowMatrix(env, flowOrder).at(env, site("<init>", 212))?;
            } else if hasAttribute(env, samRecord, FLOW_MATRiX_OLD_TAG_KR)? {
                read.readVestigialFlowMatrixFromKR(env, flowOrder)?;
            } else if hasAttribute(env, samRecord, FLOW_MATRiX_OLD_TAG_TI)? {
                read.readVestigialFlowMatrixFromTI(env, flowOrder).at(env, site("<init>", 220))?;
            } else {
                return Err(GATKException::new(format!(
                    "read missing flow matrix attribute: {FLOW_MATRIX_TAG_NAME}"
                ))
                .into_failure());
            }
            if let Some(mods) = flow::getFlowMatrixModsInstructions(
                env,
                fbargs.flowMatrixMods.as_ref().map(GlobalRef::as_obj),
                maxHmer,
            )
            .at(env, site("<init>", 226))?
            {
                read.implementMatrixMods(&mods).at(env, site("<init>", 226))?;
            }
            if !fbargs.keepBoundaryFlows {
                if read.unmappedFlag(env)? || read.hardClip(env, true, true)? == 0 {
                    read.spreadFlowLengthProbsAcrossCountsAtFlow(env, read.findFirstNonZero())?;
                }
                if read.unmappedFlag(env)? || read.hardClip(env, false, true)? == 0 {
                    read.spreadFlowLengthProbsAcrossCountsAtFlow(env, read.findLastNonZero())?;
                }
            }
            read.debugRead(env)?;
            Ok(read)
        })
    }

    fn unmappedFlag(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(invoke!(env, self.asSAMRecord(), "getReadUnmappedFlag", "()Z", &[])?.z()?)
    }
    fn reverseStrand(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(invoke!(
            env,
            self.asSAMRecord(),
            "getReadNegativeStrandFlag",
            "()Z",
            &[]
        )?
        .z()?)
    }
    fn qualities(&self, env: &mut JNIEnv) -> HtsResult<Vec<u8>> {
        let q = invoke!(env, self.asSAMRecord(), "getBaseQualities", "()[B", &[])?.l()?;
        Ok(env.convert_byte_array(JByteArray::from(q))?)
    }
    fn makeKey(&mut self, env: &mut JNIEnv, order: &str, caller: Site) -> HtsResult<()> {
        self.setDirection(Direction::REFERENCE);
        let seq = invoke!(env, self.asSAMRecord(), "getReadBases", "()[B", &[])?.l()?;
        let bases = env.convert_byte_array(JByteArray::from(seq))?;
        let s = env.new_string(order)?;
        let bytes = invoke!(env, &s, "getBytes", "()[B", &[])?.l()?;
        let encoded = env.convert_byte_array(JByteArray::from(bytes))?;
        self.key = baseArrayToKeyBytes(&bases, order, &encoded)
            .map_err(|error| {
                // Empty flow order fails at the modulo, an unmatched base at the period guard.
                let line = if encoded.is_empty() { 27 } else { 31 };
                Site::new(
                    "org.broadinstitute.hellbender.utils.read.FlowBasedKeyCodec",
                    "baseArrayToKey",
                    "FlowBasedKeyCodec.java",
                    line,
                )
                .native(error)
            })
            .at(env, caller)?;
        self.flow2base = getKeyToBase(&self.key)?;
        self.flowOrder = getFlowToBase(env, &s, self.getKeyLength())?;
        Ok(())
    }

    fn initMatrix(&mut self) -> HtsResult<()> {
        let rows = nonnegative(self.maxHmer.wrapping_add(1))?;
        self.flowMatrix = vec![vec![self.perHmerMinErrorProb; self.key.len()]; rows];
        Ok(())
    }

    fn spreadFlowLengthProbsAcrossCountsAtFlow(
        &mut self,
        env: &mut JNIEnv,
        flow: i32,
    ) -> HtsResult<()> {
        if flow < 0 {
            return Ok(());
        }
        let i = flow as usize;
        let call = self.key[i];
        if call == 0 {
            return Err(state(
                "Boundary key value should not be zero for the spreading",
            ));
        }
        if call < 0 {
            return Err(bounds(call, self.flowMatrix.len()));
        }
        let mut total = 0.0;
        for row in self.flowMatrix.iter().skip(call as usize) {
            total += row[i];
        }
        let fill = maximum(
            env,
            total / f64::from(self.maxHmer.wrapping_sub(call).wrapping_add(1)),
            self.perHmerMinErrorProb,
        )?;
        for row in self.flowMatrix.iter_mut().skip(call as usize) {
            row[i] = fill;
        }
        Ok(())
    }

    fn readFlowMatrix(&mut self, env: &mut JNIEnv, order: &str) -> HtsResult<()> {
        self.makeKey(env, order, site("readFlowMatrix", 280))?;
        if self.perHmerMinErrorProb == 0.0 {
            self.totalMinErrorProb = self.estimateMinErrorProb(env)?;
            self.perHmerMinErrorProb = self.totalMinErrorProb / f64::from(self.maxHmer);
        }
        self.initMatrix()?;
        if self.flowMatrix.is_empty() {
            return Err(bounds(0, 0));
        }
        let quals = self.qualities(env)?;
        let name = env.new_string(FLOW_MATRIX_TAG_NAME)?;
        let tp = invoke!(
            env,
            self.asSAMRecord(),
            "getSignedByteArrayAttribute",
            "(Ljava/lang/String;)[B",
            &[(&name).into()]
        )?
        .l()?;
        let tp = env.convert_byte_array(JByteArray::from(tp))?;
        let name = env.new_string(FLOW_MATRIX_T0_TAG_NAME)?;
        let tag = invoke!(
            env,
            self.asSAMRecord(),
            "getStringAttribute",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&name).into()]
        )?
        .l()?;
        let t0 = env
            .call_static_method(
                "htsjdk/samtools/SAMUtils",
                "fastqToPhred",
                "(Ljava/lang/String;)[B",
                &[(&tag).into()],
            )?
            .l()?;
        let t0 = if !t0.is_null() && self.fbargs.useT0Tag {
            let decoded = env.convert_byte_array(JByteArray::from(t0))?;
            if decoded.len() != tp.len() {
                let name = text(env, self.asSAMRecord(), "getReadName")?;
                return Err(
                    GATKException::new(format!("Illegal read len(t0)!=len(qual): {name}"))
                        .into_failure(),
                );
            }
            Some(decoded)
        } else {
            None
        };
        let mut probs = Vec::with_capacity(quals.len());
        let mut t0probs = Vec::with_capacity(if t0.is_some() { quals.len() } else { 0 });
        let math = Log10Methods::bind(env)?;
        for (i, q) in quals.into_iter().enumerate() {
            probs.push(math.pow10(env, -f64::from(q as i8) / 10.0)?);
            if let Some(zeros) = &t0 {
                let q = at(zeros, i as i32)? as i8;
                t0probs.push(math.pow10(env, -f64::from(q) / 10.0)?);
            }
        }
        let extrema = Extrema::bind(env)?;
        let mut qualOfs = 0;
        for i in 0..self.key.len() {
            let run = self.key[i];
            if run > 0 {
                self.parseSingleHmer(&probs, &tp, i, run, qualOfs)?;
            } else if run == 0 && t0.is_some() {
                self.parseZeroQuals(env, &extrema, &t0probs, i, qualOfs)?;
            }
            // The last row is deliberately excluded, even for a saturated call.
            let mut total = 0.0;
            for row in &self.flowMatrix[..self.maxHmer as usize] {
                total += row[i];
            }
            self.flowMatrix[run.min(self.maxHmer) as usize][i] =
                extrema.max(env, MINIMAL_CALL_PROB, 1.0 - total)?;
            qualOfs += run;
        }
        self.applyFilteringFlowMatrix(env)
    }

    fn parseSingleHmer(
        &mut self,
        probs: &[f64],
        tp: &[u8],
        flowIdx: usize,
        flowCall: i32,
        qualOfs: i32,
    ) -> HtsResult<()> {
        for i in qualOfs..qualOfs + flowCall {
            let delta = at(tp, i)? as i8;
            if delta != 0 {
                let loc = flowCall
                    .wrapping_add(i32::from(delta))
                    .min(self.maxHmer)
                    .max(0);
                let cell = &mut self.flowMatrix[loc as usize][flowIdx];
                let p = at(probs, i)?;
                if *cell == self.perHmerMinErrorProb {
                    *cell = p;
                } else {
                    *cell += p;
                }
            }
        }
        Ok(())
    }

    fn parseZeroQuals(
        &mut self,
        env: &mut JNIEnv,
        extrema: &Extrema,
        probs: &[f64],
        flowIdx: usize,
        qualOfs: i32,
    ) -> HtsResult<()> {
        if qualOfs == 0 || qualOfs == probs.len() as i32 {
            return Ok(());
        }
        let mut p = extrema.min(env, at(probs, qualOfs - 1)?, at(probs, qualOfs)?)?;
        if p <= self.totalMinErrorProb * 3.0 {
            p = 0.0;
        }
        let len = self.flowMatrix.len();
        let row = self.flowMatrix.get_mut(1).ok_or_else(|| bounds(1, len))?;
        row[flowIdx] = extrema.max(env, row[flowIdx], p)?;
        Ok(())
    }

    pub fn getFlowOrderString<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JString<'j>> {
        let n = self
            .fbargs
            .flowOrderCycleLength
            .min(self.flowOrder.len() as i32);
        if n < 0 {
            return Err(illegal(format!("0 > {n}")));
        }
        let bytes = env.auto_local(env.byte_array_from_slice(&self.flowOrder[..n as usize])?);
        Ok(JString::from(env.new_object(
            "java/lang/String",
            "([B)V",
            &[(&*bytes).into()],
        )?))
    }

    pub fn getFlowOrder(&self, env: &mut JNIEnv) -> HtsResult<String> {
        let s = self.getFlowOrderString(env)?;
        let s = env.auto_local(s);
        let order = env.get_string(&s)?.into();
        Ok(order)
    }

    pub fn getBases(&self, env: &mut JNIEnv) -> HtsResult<Vec<u8>> {
        let bases = invoke!(env, self.asSAMRecord(), "getReadBases", "()[B", &[])?.l()?;
        let bases = env.auto_local(JByteArray::from(bases));
        Ok(env.convert_byte_array(&*bases)?)
    }

    pub fn getMaxHmer(&self) -> i32 {
        self.maxHmer
    }
    pub fn getNFlows(&self) -> i32 {
        self.key.len() as i32
    }
    pub fn getDirection(&self) -> Direction {
        self.direction
    }

    fn getAttributeAsIntArray(
        &self,
        env: &mut JNIEnv,
        attributeName: &str,
        isSigned: bool,
    ) -> HtsResult<Option<Vec<i32>>> {
        read_utils::assertAttributeNameIsLegal(env, Some(attributeName))?;
        let name = env.new_string(attributeName)?;
        let value = invoke!(
            env,
            self.asSAMRecord(),
            "getAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[(&name).into()]
        )?
        .l()?;
        if value.is_null() {
            return Ok(None);
        }
        let decoded = if env.is_instance_of(&value, "[B")? {
            env.convert_byte_array(JByteArray::from(value))?
                .into_iter()
                .map(|v| {
                    if isSigned {
                        i32::from(v as i8)
                    } else {
                        i32::from(v)
                    }
                })
                .collect()
        } else if env.is_instance_of(&value, "[I")? {
            let a = JIntArray::from(value);
            let mut out = vec![0; env.get_array_length(&a)? as usize];
            env.get_int_array_region(&a, 0, &mut out)?;
            out
        } else if env.is_instance_of(&value, "[S")? {
            let a = JShortArray::from(value);
            let mut out = vec![0; env.get_array_length(&a)? as usize];
            env.get_short_array_region(&a, 0, &mut out)?;
            out.into_iter().map(i32::from).collect()
        } else {
            return Err(
                GATKException::ReadAttributeTypeMismatch(attributeName, "integer array")
                    .into_failure(),
            );
        };
        Ok(Some(decoded))
    }

    pub fn isValid(&self) -> bool {
        self.validKey
    }
    pub fn getProb(&self, flow: i32, hmer: i32) -> HtsResult<f64> {
        let i = hmer.min(self.maxHmer);
        let row = self
            .flowMatrix
            .get(i as usize)
            .ok_or_else(|| bounds(i, self.flowMatrix.len()))?;
        let p = at(row, flow)?;
        Ok(if p <= 1.0 { p } else { 1.0 })
    }

    pub fn applyAlignment(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        env.with_local_frame(24, |env| {
            if self.direction == Direction::SYNTHESIS && self.reverseStrand(env)? {
                self.flipMatrix(env)?;
                let key = env.new_int_array(self.getKeyLength())?;
                env.set_int_array_region(&key, 0, &self.key)?;
                env.call_static_method(
                    "org/apache/commons/lang3/ArrayUtils",
                    "reverse",
                    "([I)V",
                    &[(&key).into()],
                )?;
                env.get_int_array_region(&key, 0, &mut self.key)?;
                self.flow2base = getKeyToBase(&self.key)?;
                let order = env.byte_array_from_slice(&self.flowOrder)?;
                env.call_static_method(
                    "htsjdk/samtools/util/SequenceUtil",
                    "reverseComplement",
                    "([B)V",
                    &[(&order).into()],
                )?;
                self.flowOrder = env.convert_byte_array(&order)?;
            }
            let (left, right) = if self.isBaseFormat(env)? {
                ([0; 2], [0; 2])
            } else {
                (
                    self.findLeftClippingFromCigar(env)?,
                    self.findRightClippingFromCigar(env)?,
                )
            };
            self.applyClipping(env, left[0], left[1], right[0], right[1], false)?;
            self.setDirection(Direction::REFERENCE);
            Ok(())
        })
    }

    fn isBaseFormat(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(
            hasAttribute(env, self.asSAMRecord(), FLOW_MATRiX_OLD_TAG_TI)?
                || hasAttribute(env, self.asSAMRecord(), FLOW_MATRIX_TAG_NAME)?,
        )
    }

    fn fillFlowMatrix(
        &mut self,
        env: &mut JNIEnv,
        kh: &[i32],
        kf: &[i32],
        kdProbs: &[f64],
    ) -> HtsResult<()> {
        for (i, &h) in kh.iter().enumerate() {
            let pos = at(kf, i as i32)?;
            let row = (h & 0xff).min(self.maxHmer);
            let old = self.cell(row, pos)?;
            self.flowMatrix[row as usize][pos as usize] =
                maximum(env, old, at(kdProbs, i as i32)?)?;
        }
        Ok(())
    }

    fn cell(&self, row: i32, col: i32) -> HtsResult<f64> {
        let data = self
            .flowMatrix
            .get(row as usize)
            .ok_or_else(|| bounds(row, self.flowMatrix.len()))?;
        at(data, col)
    }

    fn implementMatrixMods(&mut self, mods: &[i32]) -> HtsResult<()> {
        for (hmer, &other) in mods.iter().enumerate() {
            if other == 0 {
                continue;
            }
            for pos in 0..self.key.len() {
                let target = self
                    .cell(other, pos as i32)
                    .map_err(|e| e.at_runtime(&[site("implementMatrixMods", 506)]))?;
                if self.flowMatrix[hmer][pos] > target {
                    self.flowMatrix[other as usize][pos] = self.flowMatrix[hmer][pos];
                }
                if hmer as i32 > other {
                    self.flowMatrix[hmer][pos] = 0.0;
                }
            }
        }
        Ok(())
    }

    fn flipMatrix(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let a = env.new_double_array(self.getNFlows())?;
        for row in &mut self.flowMatrix {
            env.set_double_array_region(&a, 0, row)?;
            env.call_static_method(
                "org/apache/commons/lang3/ArrayUtils",
                "reverse",
                "([D)V",
                &[(&a).into()],
            )?;
            env.get_double_array_region(&a, 0, row)?;
        }
        Ok(())
    }
    fn findFirstNonZero(&self) -> i32 {
        self.key
            .iter()
            .position(|&n| n != 0)
            .map_or(-1, |i| i as i32)
    }
    fn findLastNonZero(&self) -> i32 {
        self.key
            .iter()
            .rposition(|&n| n != 0)
            .map_or(-1, |i| i as i32)
    }
    fn shiftColumnUp(&mut self, col: usize, shift: usize) {
        if shift == 0 {
            return;
        }
        let n = self.flowMatrix.len();
        for i in 0..n - shift {
            self.flowMatrix[i][col] = self.flowMatrix[i + shift][col];
        }
        for row in &mut self.flowMatrix[n - shift..] {
            row[col] = 0.0;
        }
    }
    pub fn setDirection(&mut self, dir: Direction) {
        self.direction = dir;
    }

    pub fn applyBaseClipping(
        &mut self,
        env: &mut JNIEnv,
        clipLeftBase: i32,
        clipRightBase: i32,
        spread: bool,
    ) -> HtsResult<()> {
        let [left, lh] = self.findLeftClipping(clipLeftBase)?;
        let [right, rh] = self.findRightClipping(clipRightBase)?;
        let bytes = invoke!(env, self.asSAMRecord(), "getReadBases", "()[B", &[])?.l()?;
        let bytes = env.auto_local(JByteArray::from(bytes));
        let length = if bytes.is_null() {
            0
        } else {
            env.get_array_length(&*bytes)?
        };
        let remaining = length
            .wrapping_sub(clipLeftBase)
            .wrapping_sub(clipRightBase);
        let valid = remaining >= minimalReadLength.load(Ordering::Relaxed);
        if valid {
            self.applyClipping(env, left, lh, right, rh, spread)?;
        }
        self.baseClipped = true;
        self.validKey = valid;
        self.trimLeftBase = clipLeftBase;
        self.trimRightBase = clipRightBase;
        Ok(())
    }

    fn applyClipping(
        &mut self,
        env: &mut JNIEnv,
        mut left: i32,
        lh: i32,
        mut right: i32,
        rh: i32,
        spread: bool,
    ) -> HtsResult<()> {
        let n = self.getKeyLength();
        if left < 0 || right < 0 || left >= n || right >= n {
            return Err(clipError(
                env,
                "Weird read clip calculated: left/right/keyLength %d/%d/%d",
                left,
                right,
                n,
            )?);
        }
        let bound = self.maxHmer.wrapping_add(2);
        if lh < 0 || rh < 0 || lh >= bound || rh >= bound {
            return Err(clipError(
                env,
                "Weird read clip calculated: left/right/maxHmer+2 %d/%d/%d",
                lh,
                rh,
                bound,
            )?);
        }
        self.key[left as usize] = self.key[left as usize].wrapping_sub(lh);
        let mut shiftLeft = true;
        while at(&self.key, left)? == 0 {
            left += 1;
            shiftLeft = false;
        }
        let last = (n - 1 - right) as usize;
        self.key[last] = self.key[last].wrapping_sub(rh);
        let mut shiftRight = true;
        while at(&self.key, n - 1 - right)? == 0 {
            right += 1;
            shiftRight = false;
        }
        let end = n - right;
        if left > end {
            return Err(illegal(format!("{left} > {end}")));
        }
        // JNI never exposes these vectors. Discarding the prefix in place
        // preserves copyOfRange semantics without another matrix allocation.
        if left != 0 || right != 0 {
            self.key.truncate(end as usize);
            self.key.drain(..left as usize);
            self.flow2base = getKeyToBase(&self.key)?;
            self.flowOrder.truncate(end as usize);
            self.flowOrder.drain(..left as usize);
            for row in &mut self.flowMatrix {
                row.truncate(end as usize);
                row.drain(..left as usize);
            }
        } else if lh != 0 || rh != 0 {
            self.flow2base = getKeyToBase(&self.key)?;
        }
        if shiftLeft {
            if self.key.is_empty() && !self.flowMatrix.is_empty() {
                return Err(bounds(0, 0));
            }
            self.shiftColumnUp(0, lh as usize);
        }
        if shiftRight {
            if self.flowMatrix.is_empty() {
                return Err(bounds(0, 0));
            }
            let last = self.key.len().checked_sub(1).ok_or_else(|| bounds(-1, 0))?;
            self.shiftColumnUp(last, rh as usize);
        }
        if spread {
            self.spreadFlowLengthProbsAcrossCountsAtFlow(env, self.findFirstNonZero())?;
            self.spreadFlowLengthProbsAcrossCountsAtFlow(env, self.findLastNonZero())?;
        }
        Ok(())
    }

    // countClippedBases traverses a run of H/S. In contrast the old KR
    // alignment path examines only the very first or last CIGAR element.
    fn hardClip(&self, env: &mut JNIEnv, left: bool, count: bool) -> HtsResult<i32> {
        let cigar = invoke!(
            env,
            self.asSAMRecord(),
            "getCigar",
            "()Lhtsjdk/samtools/Cigar;",
            &[]
        )?
        .l()?;
        let n = invoke!(env, &cigar, "numCigarElements", "()I", &[])?.i()?;
        let mut total = 0i32;
        for i in 0..n {
            let j = if left { i } else { n - 1 - i };
            let e = invoke!(
                env,
                &cigar,
                "getCigarElement",
                "(I)Lhtsjdk/samtools/CigarElement;",
                &[j.into()]
            )?
            .l()?;
            let e = env.auto_local(e);
            let op = invoke!(
                env,
                &*e,
                "getOperator",
                "()Lhtsjdk/samtools/CigarOperator;",
                &[]
            )?
            .l()?;
            let op = env.auto_local(op);
            if !invoke!(env, &*op, "isClipping", "()Z", &[])?.z()? {
                return Ok(total);
            }
            if count && n == 1 {
                break;
            }
            let symbol = env
                .call_static_method(
                    "htsjdk/samtools/CigarOperator",
                    "enumToCharacter",
                    "(Lhtsjdk/samtools/CigarOperator;)B",
                    &[(&*op).into()],
                )?
                .b()? as u8;
            if symbol == b'H' {
                total = total.wrapping_add(invoke!(env, &*e, "getLength", "()I", &[])?.i()?);
            }
            if !count {
                return Ok(total);
            }
        }
        if !count {
            return Ok(0);
        }
        if n < 2 {
            return Err(illegal("cigar is empty or completely clipped."));
        }
        Err(illegal(format!(
            "Input cigar {} is completely clipped.",
            text(env, &cigar, "toString")?
        )))
    }

    fn findLeftClippingFromCigar(&self, env: &mut JNIEnv) -> HtsResult<[i32; 2]> {
        self.findLeftClipping(self.hardClip(env, true, false)?)
    }
    fn findRightClippingFromCigar(&self, env: &mut JNIEnv) -> HtsResult<[i32; 2]> {
        let n = self.hardClip(env, false, false)?;
        if n == 0 {
            return Ok([0, 0]);
        }
        self.findRightClipping(n)
    }
    fn findLeftClipping(&self, bases: i32) -> HtsResult<[i32; 2]> {
        flow::findLeftClipping(bases, &self.flow2base, &self.key)
    }
    fn findRightClipping(&self, bases: i32) -> HtsResult<[i32; 2]> {
        let reversed: Vec<_> = self.key.iter().rev().copied().collect();
        flow::findRightClipping(bases, &getKeyToBase(&reversed)?, &reversed)
    }

    pub fn writeKey(&self, env: &mut JNIEnv, writer: &JObject) -> HtsResult<()> {
        for k in &self.key {
            write(env, writer, &format!("{k}\n"))?;
        }
        Ok(())
    }

    pub fn writeMatrix(&self, env: &mut JNIEnv, writer: &JObject) -> HtsResult<()> {
        env.with_local_frame(32, |env| {
            let english = env
                .get_static_field("java/util/Locale", "ENGLISH", "Ljava/util/Locale;")?
                .l()?;
            let symbols = env
                .call_static_method(
                    "java/text/DecimalFormatSymbols",
                    "getInstance",
                    "(Ljava/util/Locale;)Ljava/text/DecimalFormatSymbols;",
                    &[(&english).into()],
                )?
                .l()?;
            let pattern = env.new_string("0.000000")?;
            let formatter = env.new_object(
                "java/text/DecimalFormat",
                "(Ljava/lang/String;Ljava/text/DecimalFormatSymbols;)V",
                &[(&pattern).into(), (&symbols).into()],
            )?;
            let record = self.asSAMRecord();
            let bases = invoke!(env, record, "getReadBases", "()[B", &[])?.l()?;
            let bases = env.convert_byte_array(JByteArray::from(bases))?;
            let quals = invoke!(env, record, "getBaseQualities", "()[B", &[])?.l()?;
            let ti = if hasAttribute(env, record, FLOW_MATRiX_OLD_TAG_TI)? {
                let name = env.new_string(FLOW_MATRiX_OLD_TAG_TI)?;
                invoke!(
                    env,
                    record,
                    "getByteArrayAttribute",
                    "(Ljava/lang/String;)[B",
                    &[(&name).into()]
                )?
                .l()?
            } else {
                env.new_byte_array(self.getKeyLength().wrapping_mul(3))?
                    .into()
            };
            let reverse = self.reverseStrand(env)?;
            if reverse {
                // Java reverses the record's arrays in place, not private copies.
                for a in [&quals, &ti] {
                    env.call_static_method(
                        "org/apache/commons/lang3/ArrayUtils",
                        "reverse",
                        "([B)V",
                        &[a.into()],
                    )?;
                }
            }
            let quals = env.convert_byte_array(JByteArray::from(quals))?;
            let ti = env.convert_byte_array(JByteArray::from(ti))?;
            let mut offset = 0i32;
            for (col, &call) in self.key.iter().enumerate() {
                write(env, writer, "C,R,F,B,Bi,Q,ti\n")?;
                let cols = if call != 0 {
                    if offset < 0 {
                        return Err(bounds(offset, bases.len()));
                    }
                    let base = bases.get(offset as usize).copied().unwrap_or(b'?');
                    format!(
                        "{},{offset},{},{}",
                        char::from(base),
                        at(&quals, offset)? as i8,
                        at(&ti, offset)? as i8
                    )
                } else {
                    ".,.,.,.".to_owned()
                };
                for (row, data) in self.flowMatrix.iter().enumerate() {
                    let s = invoke!(
                        env,
                        &formatter,
                        "format",
                        "(D)Ljava/lang/String;",
                        &[data[col].into()]
                    )?
                    .l()?;
                    let s = env.auto_local(JString::from(s));
                    let value: String = env.get_string(&s)?.into();
                    let dir = if reverse { 'r' } else { '.' };
                    write(
                        env,
                        writer,
                        &format!("{col},{row},{call},{cols},{dir} {value}\n"),
                    )?;
                }
                offset = offset.wrapping_add(call);
                write(env, writer, "\n")?;
            }
            Ok(())
        })
    }

    pub fn getFlowOrderArray(&self) -> &[u8] {
        &self.flowOrder
    }
    pub fn getKeyLength(&self) -> i32 {
        self.key.len() as i32
    }
    pub fn getKey(&self) -> &[i32] {
        &self.key
    }
    pub fn totalKeyBases(&self) -> i32 {
        self.key.iter().copied().fold(0, i32::wrapping_add)
    }
    pub fn isBaseClipped(&self) -> bool {
        self.baseClipped
    }

    fn unmapped(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.unmappedFlag(env)?
            || read_utils::readHasNoAssignedPosition(env, self.asSAMRecord())?)
    }
    pub fn getTrimmedStart(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let start = if self.unmapped(env)? {
            0
        } else {
            invoke!(env, self.asSAMRecord(), "getAlignmentStart", "()I", &[])?.i()?
        };
        Ok(self.trimLeftBase.wrapping_add(start))
    }
    pub fn getTrimmedEnd(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let end = if self.unmapped(env)? {
            0
        } else {
            invoke!(env, self.asSAMRecord(), "getAlignmentEnd", "()I", &[])?.i()?
        };
        Ok(end.wrapping_sub(self.trimRightBase))
    }

    fn applyFilteringFlowMatrix(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if self.fbargs.disallowLargerProbs {
            self.removeLargeProbs();
        }
        if self.fbargs.removeLongerThanOneIndels {
            self.removeLongIndels();
        }
        if self.fbargs.removeOneToZeroProbs {
            self.removeOneToZeroProbs();
        }
        if self.fbargs.lumpProbs {
            self.lumpProbs()?;
        }
        self.clipProbs();
        if self.fbargs.symmetricIndels {
            self.smoothIndels();
        }
        if self.fbargs.onlyInsOrDel {
            self.reportInsOrDel();
        }
        if self.fbargs.retainMaxNProbs {
            self.reportMaxNProbsHmer(env)?;
        }
        Ok(())
    }

    fn clipProbs(&mut self) {
        let threshold = self.perHmerMinErrorProb * 3.0;
        for (i, row) in self
            .flowMatrix
            .iter_mut()
            .take(self.maxHmer as usize)
            .enumerate()
        {
            for (p, &call) in row.iter_mut().zip(&self.key) {
                if *p <= threshold && call != i as i32 {
                    *p = self.perHmerMinErrorProb;
                }
            }
        }
    }

    fn removeLargeProbs(&mut self) {
        for i in 0..self.key.len() {
            for row in &mut self.flowMatrix {
                if row[i] > 1.0 {
                    row[i] = 1.0;
                }
            }
        }
    }

    fn removeLongIndels(&mut self) {
        for (i, &call) in self.key.iter().enumerate() {
            for (j, row) in self.flowMatrix.iter_mut().enumerate() {
                if (j as i32).wrapping_sub(call).wrapping_abs() > 1 {
                    row[i] = self.perHmerMinErrorProb;
                }
            }
        }
    }

    fn removeOneToZeroProbs(&mut self) {
        for (i, &call) in self.key.iter().enumerate() {
            if call == 0 {
                for row in self.flowMatrix.iter_mut().skip(1) {
                    row[i] = self.perHmerMinErrorProb;
                }
            }
        }
    }

    fn quantizeProbs(&self, kd: &mut [i32]) {
        let bin = f64::from(
            self.fbargs.probabilityScalingFactor.wrapping_mul(6) as f32
                / self.fbargs.probabilityQuantization as f32,
        );
        for q in kd {
            if *q > 0 {
                let n = (f64::from(*q) / bin) as i32 as i8;
                *q = i32::from((bin * f64::from(n) + 1.0) as i32 as i8);
            }
        }
    }

    fn smoothIndels(&mut self) {
        for (i, &call) in self.key.iter().enumerate() {
            if call > 1 && call < self.maxHmer {
                let h = call as usize;
                let p = (self.flowMatrix[h - 1][i] + self.flowMatrix[h + 1][i]) / 2.0;
                self.flowMatrix[h - 1][i] = p;
                self.flowMatrix[h + 1][i] = p;
            }
        }
    }

    fn reportInsOrDel(&mut self) {
        for (i, &call) in self.key.iter().enumerate() {
            if call > 1 && call < self.maxHmer {
                let h = call as usize;
                let lo = self.flowMatrix[h - 1][i];
                let hi = self.flowMatrix[h + 1][i];
                if lo > self.perHmerMinErrorProb && hi > self.perHmerMinErrorProb {
                    self.flowMatrix[if lo > hi { h + 1 } else { h - 1 }][i] =
                        self.perHmerMinErrorProb;
                }
            }
        }
    }

    fn lumpProbs(&mut self) -> HtsResult<()> {
        for i in 0..self.maxHmer {
            for (j, &call) in self.key.iter().enumerate() {
                let p = self.flowMatrix[i as usize][j];
                if p <= self.perHmerMinErrorProb {
                    continue;
                }
                let target = match i.wrapping_sub(call) {
                    x if x < -1 => call.wrapping_sub(1),
                    x if x > 1 => call.wrapping_add(1),
                    _ => continue,
                };
                let n = self.flowMatrix.len();
                self.flowMatrix
                    .get_mut(target as usize)
                    .ok_or_else(|| bounds(target, n))?[j] += p;
                self.flowMatrix[i as usize][j] = self.perHmerMinErrorProb;
            }
        }
        Ok(())
    }

    fn reportMaxNProbsHmer(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let n = nonnegative(self.maxHmer)?;
        for (i, &call) in self.key.iter().enumerate() {
            let k = call.wrapping_add(1) / 2;
            let threshold =
                Self::findKthLargest(env, self.flowMatrix[..n].iter().map(|row| row[i]), k + 1)?;
            for row in &mut self.flowMatrix[..n] {
                if row[i] < threshold {
                    row[i] = self.perHmerMinErrorProb;
                }
            }
        }
        Ok(())
    }

    fn findKthLargest(env: &mut JNIEnv, nums: impl Iterator<Item = f64>, k: i32) -> HtsResult<f64> {
        env.with_local_frame(12, |env| {
            let q = env.new_object("java/util/PriorityQueue", "(I)V", &[k.into()])?;
            for n in nums {
                let boxed = env
                    .call_static_method(
                        "java/lang/Double",
                        "valueOf",
                        "(D)Ljava/lang/Double;",
                        &[n.into()],
                    )?
                    .l()?;
                let boxed = env.auto_local(boxed);
                invoke!(
                    env,
                    &q,
                    "offer",
                    "(Ljava/lang/Object;)Z",
                    &[(&*boxed).into()]
                )?;
                if invoke!(env, &q, "size", "()I", &[])?.i()? > k {
                    let item = invoke!(env, &q, "poll", "()Ljava/lang/Object;", &[])?.l()?;
                    env.delete_local_ref(item)?;
                }
            }
            let top = invoke!(env, &q, "peek", "()Ljava/lang/Object;", &[])?.l()?;
            Ok(invoke!(env, &top, "doubleValue", "()D", &[])?.d()?)
        })
    }

    fn phredToProb(&self, env: &mut JNIEnv, kq: &[i32]) -> HtsResult<Vec<f64>> {
        let math = Log10Methods::bind(env)?;
        let extrema = Extrema::bind(env)?;
        kq.iter()
            .map(|&q| {
                let p = math.pow10(
                    env,
                    f64::from(q.wrapping_neg()) / f64::from(self.fbargs.probabilityScalingFactor),
                )?;
                extrema.max(env, p, self.perHmerMinErrorProb)
            })
            .collect()
    }

    pub fn setMinimalReadLength(length: i32) {
        minimalReadLength.store(length, Ordering::Relaxed);
    }

    fn warnVestigial(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let desc = text(env, self.asSAMRecord(), "toString")?;
        if !warned.swap(true, Ordering::Relaxed) {
            logging_utils::log(
                env,
                OWNER,
                "warn",
                &format!("Vestigial read format detected: {desc}"),
            )?;
        }
        Ok(())
    }

    fn readVestigialFlowMatrixFromTI(&mut self, env: &mut JNIEnv, order: &str) -> HtsResult<()> {
        self.warnVestigial(env)?;
        self.makeKey(env, order, site("readVestigialFlowMatrixFromTI", 1005))?;
        self.initMatrix()?;
        let quals = self.qualities(env)?;
        let tag = env.new_string(FLOW_MATRiX_OLD_TAG_TI)?;
        let ti = invoke!(
            env,
            self.asSAMRecord(),
            "getByteArrayAttribute",
            "(Ljava/lang/String;)[B",
            &[(&tag).into()]
        )?
        .l()?;
        let ti = env.convert_byte_array(JByteArray::from(ti))?;
        let mut probs = Vec::with_capacity(quals.len());
        let math = Log10Methods::bind(env)?;
        let extrema = Extrema::bind(env)?;
        for &q in &quals {
            let q = q as i8;
            if q < 0 {
                return Err(illegal(format!("qual must be >= 0.0 but got {q}.0")));
            }
            probs.push(math.pow10(env, f64::from(q) / -10.0)? * 2.0);
        }
        let mut ofs = 0;
        for (i, &run) in self.key.iter().enumerate() {
            if run == 1 {
                probs[ofs as usize] = at(&probs, ofs)? / 2.0;
            }
            let h = run as usize;
            if run <= self.maxHmer {
                let p = if run > 0 { 1.0 - at(&probs, ofs)? } else { 1.0 };
                self.flowMatrix[h][i] = extrema.max(env, MINIMAL_CALL_PROB, p)?;
            }
            if run != 0 {
                if at(&quals, ofs)? != 40 {
                    let other = if at(&ti, ofs)? == 0 { run - 1 } else { run + 1 };
                    if other <= self.maxHmer && run <= self.maxHmer {
                        self.flowMatrix[other as usize][i] =
                            at(&probs, ofs)? / self.flowMatrix[h][i];
                    }
                    if run <= self.maxHmer {
                        let denominator = self.flowMatrix[h][i];
                        self.flowMatrix[h][i] /= denominator;
                    }
                }
                ofs += run;
            }
        }
        self.applyFilteringFlowMatrix(env)
    }

    fn readVestigialFlowMatrixFromKR(&mut self, env: &mut JNIEnv, order: &str) -> HtsResult<()> {
        self.warnVestigial(env)?;
        self.key = self
            .getAttributeAsIntArray(env, FLOW_MATRiX_OLD_TAG_KR, true)?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        self.flow2base = getKeyToBase(&self.key)?;
        let order = env.new_string(order)?;
        self.flowOrder = getFlowToBase(env, &order, self.getKeyLength())?;
        self.initMatrix()?;
        let kh = self.getAttributeAsIntArray(env, FLOW_MATRiX_OLD_TAG_KH, true)?;
        let kf = self.getAttributeAsIntArray(env, FLOW_MATRiX_OLD_TAG_KF, false)?;
        let kd = self.getAttributeAsIntArray(env, FLOW_MATRiX_OLD_TAG_KD, true)?;
        let indices: Vec<i32> = (0..self.getKeyLength()).collect();
        let kh = addAll(env, kh.as_deref(), &self.key)?;
        let kf = addAll(env, kf.as_deref(), &indices)?;
        let mut kd = addAll(env, kd.as_deref(), &vec![0; self.key.len()])?;
        self.quantizeProbs(&mut kd);
        let probabilities = self.phredToProb(env, &kd)?;
        self.fillFlowMatrix(env, &kh, &kf, &probabilities)?;
        self.applyFilteringFlowMatrix(env)
    }

    fn estimateMinErrorProb(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        let mut maxQual = 0;
        for q in self.qualities(env)? {
            maxQual = maxQual.max(q as i8);
        }
        if maxQual == 0 {
            maxQual = 40;
        }
        Ok(math_utils::pow10(env, -f64::from(maxQual) / 10.0)?)
    }

    fn debugRead(&self, env: &mut JNIEnv) -> HtsResult<()> {
        // Java holds a static final logger, but the effective level can change.
        static LOGGER: std::sync::OnceLock<GlobalRef> = std::sync::OnceLock::new();
        if LOGGER.get().is_none() {
            let logger = logging_utils::getLogger(env, OWNER)?;
            let _ = LOGGER.set(env.new_global_ref(&logger)?);
        }
        let logger = LOGGER
            .get()
            .expect("FlowBasedRead logger initialized")
            .as_obj();
        if !invoke!(env, logger, "isDebugEnabled", "()Z", &[])?.z()? {
            return Ok(());
        }
        let record = self.asSAMRecord();
        let name = text(env, record, "getReadName")?;
        let len = invoke!(env, record, "getReadLength", "()I", &[])?.i()?;
        let start = invoke!(env, record, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, record, "getEnd", "()I", &[])?.i()?;
        let reverse = self.reverseStrand(env)?;
        let cigar = text(env, record, "getCigarString")?;
        let msg = env.new_string(format!(
            "cons: name: {name} len: {len} loc: {start}-{end} rev: {reverse} cigar:{cigar}"
        ))?;
        invoke!(
            env,
            logger,
            "debug",
            "(Ljava/lang/String;)V",
            &[(&msg).into()]
        )?;
        let seq = invoke!(env, record, "getReadBases", "()[B", &[])?.l()?;
        let bases = env.new_object("java/lang/String", "([B)V", &[(&seq).into()])?;
        debugString(env, logger, "     bases: ", &bases)?;
        let chars: Vec<u16> = self
            .key
            .iter()
            .map(|&i| i.wrapping_add(if i < 10 { 48 } else { 55 }) as u16)
            .collect();
        let a = env.new_char_array(self.getKeyLength())?;
        env.set_char_array_region(&a, 0, &chars)?;
        let key = env.new_object("java/lang/String", "([C)V", &[(&a).into()])?;
        debugString(env, logger, "       key: ", &key)
    }
}

fn debugString(env: &mut JNIEnv, logger: &JObject, label: &str, value: &JObject) -> HtsResult<()> {
    let prefix = env.new_string(label)?;
    let msg = invoke!(
        env,
        &prefix,
        "concat",
        "(Ljava/lang/String;)Ljava/lang/String;",
        &[value.into()]
    )?
    .l()?;
    invoke!(
        env,
        logger,
        "debug",
        "(Ljava/lang/String;)V",
        &[(&msg).into()]
    )?;
    Ok(())
}

fn addAll(env: &mut JNIEnv, first: Option<&[i32]>, second: &[i32]) -> HtsResult<Vec<i32>> {
    env.with_local_frame(8, |env| {
        let a = if let Some(values) = first {
            let a = env.new_int_array(values.len() as i32)?;
            env.set_int_array_region(&a, 0, values)?;
            JObject::from(a)
        } else {
            JObject::null()
        };
        let b = env.new_int_array(second.len() as i32)?;
        env.set_int_array_region(&b, 0, second)?;
        let all = JIntArray::from(
            env.call_static_method(
                "org/apache/commons/lang3/ArrayUtils",
                "addAll",
                "([I[I)[I",
                &[(&a).into(), (&b).into()],
            )?
            .l()?,
        );
        let mut result = vec![0; env.get_array_length(&all)? as usize];
        env.get_int_array_region(&all, 0, &mut result)?;
        Ok(result)
    })
}

fn write(env: &mut JNIEnv, writer: &JObject, msg: &str) -> HtsResult<()> {
    let s = env.auto_local(env.new_string(msg)?);
    invoke!(
        env,
        writer,
        "write",
        "(Ljava/lang/String;)V",
        &[(&*s).into()]
    )?;
    Ok(())
}

fn clipError(
    env: &mut JNIEnv,
    pattern: &str,
    left: i32,
    right: i32,
    bound: i32,
) -> HtsResult<Failure> {
    env.with_local_frame(12, |env| {
        let class = env.find_class("java/lang/Integer")?;
        let mut boxed = |n: i32| {
            env.call_static_method(&class, "valueOf", "(I)Ljava/lang/Integer;", &[n.into()])?
                .l()
        };
        let a = boxed(left)?;
        let b = boxed(right)?;
        let c = boxed(bound)?;
        Ok(state(logging_utils::format(env, pattern, &[&a, &b, &c])?))
    })
}

use jni::objects::{JClass, JStaticMethodID};
use jni::signature::{Primitive, ReturnType};
use jni::sys::jvalue;

/// Bind the two JDK double overloads in the constructor's JNI frame.
struct Extrema<'j> {
    class: JClass<'j>,
    min: JStaticMethodID,
    max: JStaticMethodID,
}

impl<'j> Extrema<'j> {
    fn bind(env: &mut JNIEnv<'j>) -> HtsResult<Self> {
        let class = env.find_class("java/lang/Math")?;
        let min = env.get_static_method_id(&class, "min", "(DD)D")?;
        let max = env.get_static_method_id(&class, "max", "(DD)D")?;
        Ok(Self { class, min, max })
    }

    fn min(&self, env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
        self.call(env, self.min, a, b)
    }

    fn max(&self, env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
        self.call(env, self.max, a, b)
    }

    fn call(&self, env: &mut JNIEnv, id: JStaticMethodID, a: f64, b: f64) -> HtsResult<f64> {
        // SAFETY: bind resolves both IDs on the same retained Math class, signature (DD)D.
        Ok(unsafe {
            env.call_static_method_unchecked(
                &self.class,
                id,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: a }, jvalue { d: b }],
            )?
            .d()?
        })
    }
}
