//! Flow-based SNV and per-base quality estimates for HTSJDK records.
#![allow(non_snake_case)]
use crate::{
    add_flow_snv_quality_argument_collection::{AddFlowSNVQualityArgumentCollection, SnvqModeEnum},
    flow_based_argument_collection::FlowBasedArgumentCollection,
    flow_based_read::FlowBasedRead,
    flow_based_read_utils::{calcFlowOrderLength, ReadGroupCache},
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
    series_stats::SeriesStats,
};
use jni::{
    objects::{JByteArray, JClass, JObject, JStaticMethodID, JString},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

pub const PHRED_ASCII_BASE: char = '!';
pub const ERROR_PROB_BAND_1LESS: usize = 0;
pub const ERROR_PROB_BAND_KEY: usize = 1;
pub const ERROR_PROB_BAND_1MORE: usize = 2;
pub const ERROR_PROB_BANDS: usize = 3;
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.featuremapping.AddFlowSNVQuality";
const SAM_UTILS: &str = "htsjdk/samtools/SAMUtils";
const GENERATE: &str = "generateFlowReadBaseAndSNVQErrorProbabilities";
fn site(name: &'static str, line: i32) -> Site {
    Site::new(OWNER, name, "AddFlowSNVQuality.java", line)
}
fn bounds(index: i32, len: usize) -> Failure {
    Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"))
}

pub struct AddFlowSNVQuality {
    pub fbargs: FlowBasedArgumentCollection,
    pub aqArgs: AddFlowSNVQualityArgumentCollection,
    pub minLikelihoodProbRate: f64,
    pub maxQualityScore: i32,
    readGroups: ReadGroupCache,
    inputQualStats: SeriesStats,
    outputBQStats: SeriesStats,
    outputQAltStats: SeriesStats,
    outputQCalledStats: SeriesStats,
    outputSumPStats: SeriesStats,
}
pub struct ReadProbs {
    pub baseProbs: Vec<f64>,
    pub snvqProbs: Vec<Vec<f64>>,
}
type ErrorBands = [Vec<f64>; ERROR_PROB_BANDS];

#[derive(Clone, Copy)]
struct Maximum {
    left: u64,
    right: u64,
    value: f64,
}
#[derive(Clone, Copy)]
struct SquareRoot {
    input: u64,
    value: f64,
}
#[derive(Clone, Copy)]
struct Phred {
    input: u64,
    quality: u8,
}

fn slot(bits: u64) -> usize {
    (bits.wrapping_mul(0x9e3779b97f4a7c15) >> 58) as usize
}

// All methods are resolved on the actual Math class in the current read's frame.
// Keep the JDK's double operations and Math.round(D)J at the conversion boundary.
struct Math<'j> {
    // Per-read, exact-operand caches. A collision only evicts the old value.
    // Never canonicalize NaNs or equate negative and positive zero.
    maxima: [std::cell::Cell<Option<Maximum>>; 64],
    roots: [std::cell::Cell<Option<SquareRoot>>; 64],
    scores: [std::cell::Cell<Option<Phred>>; 64],
    class: JClass<'j>,
    max: JStaticMethodID,
    log10: JStaticMethodID,
    round: JStaticMethodID,
    sqrt: JStaticMethodID,
}
impl<'j> Math<'j> {
    fn bind(env: &mut JNIEnv<'j>) -> HtsResult<Self> {
        let class = env.find_class("java/lang/Math")?;
        Ok(Self {
            maxima: std::array::from_fn(|_| std::cell::Cell::new(None)),
            roots: std::array::from_fn(|_| std::cell::Cell::new(None)),
            scores: std::array::from_fn(|_| std::cell::Cell::new(None)),
            max: env.get_static_method_id(&class, "max", "(DD)D")?,
            log10: env.get_static_method_id(&class, "log10", "(D)D")?,
            round: env.get_static_method_id(&class, "round", "(D)J")?,
            sqrt: env.get_static_method_id(&class, "sqrt", "(D)D")?,
            class,
        })
    }
    fn max(&self, env: &mut JNIEnv, x: f64, y: f64) -> HtsResult<f64> {
        let (left, right) = (x.to_bits(), y.to_bits());
        let saved = &self.maxima[slot(left ^ right.rotate_left(29))];
        if let Some(m) = saved.get() {
            if m.left == left && m.right == right {
                return Ok(m.value);
            }
        }
        // SAFETY: bind retained Math and its static max(DD)D.
        let value = unsafe {
            env.call_static_method_unchecked(
                &self.class,
                self.max,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }, jvalue { d: y }],
            )?
            .d()?
        };
        if value.is_finite() {
            saved.set(Some(Maximum { left, right, value }));
        }
        Ok(value)
    }
    fn sqrt(&self, env: &mut JNIEnv, x: f64) -> HtsResult<f64> {
        let input = x.to_bits();
        let saved = &self.roots[slot(input)];
        if let Some(m) = saved.get() {
            if m.input == input {
                return Ok(m.value);
            }
        }
        // SAFETY: bind retained Math and its static sqrt(D)D.
        let value = unsafe {
            env.call_static_method_unchecked(
                &self.class,
                self.sqrt,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }],
            )?
            .d()?
        };
        if value.is_finite() {
            saved.set(Some(SquareRoot { input, value }));
        }
        Ok(value)
    }
    fn phred(&self, env: &mut JNIEnv, p: f64) -> HtsResult<u8> {
        let input = p.to_bits();
        let saved = &self.scores[slot(input)];
        if let Some(entry) = saved.get() {
            if entry.input == input {
                return Ok(entry.quality);
            }
        }
        // SAFETY: both IDs were resolved on this retained Math class by bind.
        let (score, rounded) = unsafe {
            let log = env
                .call_static_method_unchecked(
                    &self.class,
                    self.log10,
                    ReturnType::Primitive(Primitive::Double),
                    &[jvalue { d: p }],
                )?
                .d()?;
            let score = -10.0 * log;
            let rounded = env
                .call_static_method_unchecked(
                    &self.class,
                    self.round,
                    ReturnType::Primitive(Primitive::Long),
                    &[jvalue { d: score }],
                )?
                .j()?;
            (score, rounded)
        };
        let quality = rounded as u8;
        // Reuse only the final byte for the identical probability in this read.
        // A positive finite double has |log10| < 324. Keep a margin well above
        // two log10 ulps scaled by 10 at a half-integer. Near that boundary,
        // always repeat the JDK calls, including after a JIT transition.
        if score.is_finite() && (score - rounded as f64).abs() < 0.5 - 1e-9 {
            saved.set(Some(Phred { input, quality }));
        }
        Ok(quality)
    }
}

struct FlowWindow<'a> {
    key: &'a [i32],
    bands: &'a ErrorBands,
    // The first cycle. Later cycles repeat only for choosing the alternate base.
    order: &'a [u8],
}

impl AddFlowSNVQuality {
    pub fn new(
        fbargs: FlowBasedArgumentCollection,
        aqArgs: AddFlowSNVQualityArgumentCollection,
    ) -> Self {
        Self {
            fbargs,
            aqArgs,
            minLikelihoodProbRate: 1e-6,
            maxQualityScore: 60,
            readGroups: ReadGroupCache::default(),
            inputQualStats: SeriesStats::default(),
            outputBQStats: SeriesStats::default(),
            outputQAltStats: SeriesStats::default(),
            outputQCalledStats: SeriesStats::default(),
            outputSumPStats: SeriesStats::default(),
        }
    }

    fn extractErrorProbBands(
        env: &mut JNIEnv,
        math: &Math,
        flowRead: &FlowBasedRead,
        minValue: f64,
    ) -> HtsResult<ErrorBands> {
        let key = flowRead.getKey();
        let mut result: ErrorBands = std::array::from_fn(|_| vec![minValue; key.len()]);
        for (i, &k) in key.iter().enumerate() {
            let f = i as i32;
            result[ERROR_PROB_BAND_KEY][i] = math.max(env, flowRead.getProb(f, k)?, minValue)?;
            if k > 0 {
                result[ERROR_PROB_BAND_1LESS][i] =
                    math.max(env, flowRead.getProb(f, k - 1)?, minValue)?;
            }
            if k < flowRead.getMaxHmer() {
                result[ERROR_PROB_BAND_1MORE][i] =
                    math.max(env, flowRead.getProb(f, k + 1)?, minValue)?;
            }
        }
        Ok(result)
    }

    pub fn sliceIsValidForConsideration(slice: &[i32], flowOrderLength: i32) -> bool {
        let mut consecutiveZeros = 0;
        for &k in slice {
            if k != 0 {
                consecutiveZeros = 0;
            } else {
                consecutiveZeros += 1;
                if consecutiveZeros >= flowOrderLength.wrapping_sub(1) {
                    return false;
                }
            }
        }
        true
    }

    fn sliceProbs(
        slice: &[i32],
        minIndex: usize,
        w: &FlowWindow,
        flow: usize,
        sideFlow: usize,
    ) -> HtsResult<[f64; 3]> {
        let (mut accumulatedP, mut p1, mut p2) = (1.0, 0.0, 0.0);
        for (i, &v) in slice.iter().enumerate() {
            let key_i = minIndex + i;
            let hmer = w.key[key_i];
            let band = if v == hmer.wrapping_sub(1) {
                ERROR_PROB_BAND_1LESS
            } else if v == hmer.wrapping_add(1) {
                ERROR_PROB_BAND_1MORE
            } else if v == hmer {
                ERROR_PROB_BAND_KEY
            } else {
                return Err(site("sliceProbs",588).native(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: slice[i] and hmer are too far apart: {v} {hmer}"))));
            };
            let p = w.bands[band][key_i];
            accumulatedP *= p;
            if key_i == flow {
                p1 = p;
            }
            if key_i == sideFlow {
                p2 = p;
            }
        }
        Ok([accumulatedP, p1, p2])
    }

    fn getSnvq(
        env: &mut JNIEnv,
        math: &Math,
        [sliceP, p1, p2]: [f64; 3],
        mode: Option<SnvqModeEnum>,
    ) -> HtsResult<f64> {
        Ok(match mode {
            Some(SnvqModeEnum::Legacy) => sliceP,
            Some(SnvqModeEnum::Optimistic) => p1 * p2,
            Some(SnvqModeEnum::Pessimistic) => 1.0 - (1.0 - p1) * (1.0 - p2),
            Some(SnvqModeEnum::Geometric) => {
                math.sqrt(env, (p1 * p2) * (1.0 - (1.0 - p1) * (1.0 - p2)))?
            }
            None => return Err(site("getSnvq", 568).native(Failure(
                3,
                "org.broadinstitute.hellbender.exceptions.GATKException: unknown snvqMode: null"
                    .into(),
            ))),
        })
    }

    fn generateSidedHmerBaseErrorProbability(
        &self,
        env: &mut JNIEnv,
        math: &Math,
        w: &FlowWindow,
        flow: usize,
        sideIncr: isize,
        allBaseProb: &mut Vec<(u8, f64)>,
    ) -> HtsResult<f64> {
        let length = w.order.len();
        let minIndex = flow.saturating_sub(length - 1);
        let maxIndex = (flow + length - 1).min(w.key.len() - 1);
        let mut slice = w.key[minIndex..=maxIndex].to_vec();
        let keyP = Self::sliceProbs(&slice, minIndex, w, flow, flow)?[0];
        let mut sumP = keyP;
        let directions = [sideIncr, -sideIncr];
        let count = if w.key[flow] == 1 { 2 } else { 1 };
        for &incr in &directions[..count] {
            let mut next = flow as isize + incr;
            while next >= minIndex as isize && next <= maxIndex as isize {
                let sideFlow = next as usize;
                // The Java copy differs in exactly two cells. Restore both before
                // considering another neighbor. Accumulate in LinkedList order.
                slice[sideFlow - minIndex] = w.key[sideFlow].wrapping_add(1);
                slice[flow - minIndex] = w.key[flow].wrapping_sub(1);
                if Self::sliceIsValidForConsideration(&slice, length as i32) {
                    let p = Self::sliceProbs(&slice, minIndex, w, flow, sideFlow)?;
                    let altByte = w.order[sideFlow % length];
                    let value = Self::getSnvq(env, math, p, self.aqArgs.snvMode)
                        .at(env, site("generateSidedHmerBaseErrorProbability", 549))?;
                    // LinkedHashMap.put replaces the value of an earlier key.
                    if let Some((_, previous)) =
                        allBaseProb.iter_mut().find(|(key, _)| *key == altByte)
                    {
                        *previous = value;
                    } else {
                        allBaseProb.push((altByte, value));
                    }
                    sumP += p[0];
                }
                slice[sideFlow - minIndex] = w.key[sideFlow];
                slice[flow - minIndex] = w.key[flow];
                if w.key[sideFlow] != 0 {
                    break;
                }
                next += incr;
            }
        }
        Ok(1.0 - keyP / sumP)
    }

    fn generateHmerBaseErrorProbabilities(
        &self,
        env: &mut JNIEnv,
        math: &Math,
        w: &FlowWindow,
        flow: usize,
        maps: &mut [Vec<(u8, f64)>; 2],
    ) -> HtsResult<[f64; 2]> {
        let mut errorProbs = [0.0, 0.0];
        for v in maps.iter_mut() {
            v.clear();
        }
        errorProbs[0] = self
            .generateSidedHmerBaseErrorProbability(env, math, w, flow, -1, &mut maps[0])
            .at(env, site("generateHmerBaseErrorProbabilities", 487))?;
        if w.key[flow] != 1 {
            errorProbs[1] = self
                .generateSidedHmerBaseErrorProbability(env, math, w, flow, 1, &mut maps[1])
                .at(env, site("generateHmerBaseErrorProbabilities", 489))?;
        }
        Ok(errorProbs)
    }

    fn generateFlowReadBaseAndSNVQErrorProbabilities(
        &self,
        env: &mut JNIEnv,
        math: &Math,
        fbRead: &FlowBasedRead,
        order: &[u8],
    ) -> HtsResult<ReadProbs> {
        let key = fbRead.getKey();
        let bands = Self::extractErrorProbBands(env, math, fbRead, self.minLikelihoodProbRate)?;
        let w = FlowWindow {
            key,
            bands: &bands,
            order,
        };
        let bases = fbRead.getBases(env)?;
        let mut baseProbs = vec![0.0; bases.len()];
        let mut snvqProbs = vec![vec![0.0; bases.len()]; order.len()];
        let mut maps: [Vec<(u8, f64)>; 2] =
            std::array::from_fn(|_| Vec::with_capacity(order.len()));
        let mut base = 0usize;
        for (flow, &hmerLength) in key.iter().enumerate() {
            if hmerLength == 0 {
                continue;
            }
            if order.is_empty() {
                return Err(site(GENERATE, 362).native(Failure(
                    3,
                    "java.lang.ArithmeticException: / by zero".into(),
                )));
            }
            let flow_i = flow % order.len();
            let errors = self
                .generateHmerBaseErrorProbabilities(env, math, &w, flow, &mut maps)
                .at(env, site(GENERATE, 366))?;
            let last = base.wrapping_add(hmerLength as usize).wrapping_sub(1);
            if base >= bases.len() {
                return Err(site(GENERATE, 369).native(bounds(base as i32, bases.len())));
            }
            if last >= bases.len() {
                return Err(site(GENERATE, 385).native(bounds(last as i32, bases.len())));
            }
            baseProbs[base] = errors[0];
            if hmerLength > 1 {
                baseProbs[last] = errors[1];
            }
            for (i, (&b, row)) in order.iter().zip(&mut snvqProbs).enumerate() {
                let alt = |side: usize| maps[side].iter().find(|v| v.0 == b).map(|v| v.1);
                if let Some(p) = alt(0) {
                    row[base] = p;
                } else if i != flow_i {
                    row[base] = self.minLikelihoodProbRate;
                }
                if hmerLength > 1 {
                    if let Some(p) = alt(1) {
                        row[base + 1..last].fill(self.minLikelihoodProbRate);
                        row[last] = p;
                    } else if i != flow_i {
                        row[base + 1..=last].fill(self.minLikelihoodProbRate);
                    }
                }
            }
            base = last + 1;
            if base == bases.len() {
                baseProbs[last] = bands[ERROR_PROB_BAND_KEY][flow];
            }
        }
        for (ofs, &calledBase) in bases.iter().enumerate() {
            let mut altP = 0.0;
            let mut calledIndex = None;
            for (i, (&b, row)) in order.iter().zip(&mut snvqProbs).enumerate() {
                if calledBase != b {
                    row[ofs] = math.max(env, self.minLikelihoodProbRate, row[ofs])?;
                    altP += row[ofs];
                } else {
                    calledIndex = Some(i);
                }
            }
            let called =
                calledIndex.ok_or_else(|| site(GENERATE, 429).native(bounds(-1, order.len())))?;
            snvqProbs[called][ofs] = math.max(env, 0.0, 1.0 - altP)?;
            baseProbs[ofs] = 1.0 - snvqProbs[called][ofs];
        }
        Ok(ReadProbs {
            baseProbs,
            snvqProbs,
        })
    }

    fn convertErrorProbToPhred(
        &self,
        env: &mut JNIEnv,
        math: &Math,
        errorProb: &[f64],
    ) -> HtsResult<Vec<u8>> {
        errorProb
            .iter()
            .map(|&p| {
                if p == 0.0 {
                    Ok(self.maxQualityScore as u8)
                } else {
                    math.phred(env, p)
                }
            })
            .collect()
    }

    fn convertErrorProbToFastq<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        math: &Math,
        errorProb: &[f64],
    ) -> HtsResult<JObject<'j>> {
        let values = self.convertErrorProbToPhred(env, math, errorProb)?;
        let phred = env.byte_array_from_slice(&values)?;
        Ok(env
            .call_static_method(
                SAM_UTILS,
                "phredToFastq",
                "([B)Ljava/lang/String;",
                &[(&phred).into()],
            )
            .at(env, site("convertErrorProbToFastq", 305))?
            .l()?)
    }

    pub fn attrNameForNonCalledBase(env: &mut JNIEnv, nonCalledBase: u16) -> HtsResult<String> {
        use jni::objects::JValue;
        let lower = env
            .call_static_method(
                "java/lang/Character",
                "toLowerCase",
                "(C)C",
                &[JValue::Char(nonCalledBase)],
            )?
            .c()?;
        let chars = env.new_char_array(2)?;
        env.set_char_array_region(&chars, 0, &[u16::from(b'q'), lower])?;
        let name =
            JString::from(env.new_object("java/lang/String", "([C)V", &[(&chars).into()])?);
        let result = env.get_string(&name)?.into();
        Ok(result)
    }

    fn attrAt(env: &mut JNIEnv, order: &JObject, i: i32) -> HtsResult<(u16, String)> {
        let base = invoke!(env, order, "charAt", "(I)C", &[i.into()])?.c()?;
        Ok((base, Self::attrNameForNonCalledBase(env, base)?))
    }

    fn setQuality(
        &self,
        read: &mut ReadData,
        math: &Math,
        tag: &str,
        values: &[f64],
    ) -> HtsResult<()> {
        let value = self.convertErrorProbToFastq(read.env, math, values)?;
        crate::read_utils::assertAttributeNameIsLegal(read.env, Some(tag)).at_pending(
            read.env,
            Site::new(
                "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter",
                "setAttribute",
                "SAMRecordToGATKReadAdapter.java",
                698,
            ),
        )?;
        read.setStringAttribute(tag, &value)
    }

    fn getBytes(env: &mut JNIEnv, s: &JObject) -> HtsResult<Vec<u8>> {
        let bytes = JByteArray::from(invoke!(env, s, "getBytes", "()[B", &[])?.l()?);
        Ok(env.convert_byte_array(&bytes)?)
    }

    fn pow10(env: &mut JNIEnv, p: f64) -> HtsResult<f64> {
        Ok(env
            .call_static_method("java/lang/Math", "pow", "(DD)D", &[10.0.into(), p.into()])?
            .d()?)
    }

    fn flowOrder(
        &mut self,
        read: &mut ReadData,
        header: &JObject,
    ) -> HtsResult<(jni::objects::GlobalRef, i32)> {
        let info = self
            .readGroups
            .getReadGroupInfo(read.env, header, &read.obj)?;
        let order = info
            .flowOrder
            .clone()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        Ok((order, info.maxClass))
    }

    pub(crate) fn addBaseQuality(
        &mut self,
        read: &mut ReadData,
        header: &JObject,
    ) -> HtsResult<()> {
        let maxPhredScore = self.aqArgs.maxPhredScore;
        if !maxPhredScore.is_nan() {
            self.maxQualityScore = maxPhredScore as i32;
            self.minLikelihoodProbRate = Self::pow10(read.env, -maxPhredScore / 10.0)?;
        }
        let (order, maxClass) = self
            .flowOrder(read, header)
            .at(read.env, site("addBaseQuality", 280))?;
        let order: &JString = order.as_obj().into();
        let text: String = read.env.get_string(order)?.into();
        let fbRead = FlowBasedRead::fromRead(read.env, &read.obj, &text, maxClass, &self.fbargs)
            .at(read.env, site("addBaseQuality", 281))?;
        let length = calcFlowOrderLength(read.env, order)
            .at(read.env, site("addBaseQuality", 282))? as usize;
        let bytes = Self::getBytes(read.env, order)?;
        let cycle = bytes.get(..length).ok_or_else(|| {
            site("addBaseQuality", 285).native(bounds(bytes.len() as i32, bytes.len()))
        })?;
        let math = Math::bind(read.env)?;
        let readProbs = self
            .generateFlowReadBaseAndSNVQErrorProbabilities(read.env, &math, &fbRead, cycle)
            .at(read.env, site("addBaseQuality", 285))?;
        if let Some(tag) = &self.aqArgs.outputQualityAttribute {
            self.setQuality(read, &math, tag, &readProbs.baseProbs)
                .at(read.env, site("addBaseQuality", 289))?;
        } else {
            let phred = self.convertErrorProbToPhred(read.env, &math, &readProbs.baseProbs)?;
            read.setBaseQualitiesFromBytes(&phred)
                .at(read.env, site("addBaseQuality", 291))?;
        }
        for (i, row) in readProbs.snvqProbs.iter().enumerate() {
            let (_, name) = Self::attrAt(read.env, order, i as i32)
                .at(read.env, site("addBaseQuality", 294))?;
            self.setQuality(read, &math, &name, row)
                .at(read.env, site("addBaseQuality", 295))?;
        }
        Ok(())
    }

    fn fastqToPhred(env: &mut JNIEnv, q: u8) -> HtsResult<i32> {
        Ok(env
            .call_static_method(
                SAM_UTILS,
                "fastqToPhred",
                "(C)I",
                &[jni::objects::JValue::Char(q as i8 as u16)],
            )?
            .i()?)
    }

    fn collectInputStats(&mut self, read: &mut ReadData) -> HtsResult<()> {
        for q in read.getBaseQualitiesNoCopy()? {
            self.inputQualStats.addInt(read.env, q as i8 as i32)?;
        }
        Ok(())
    }

    fn attributeBytes(read: &mut ReadData, tag: &str) -> HtsResult<Vec<u8>> {
        let value = read.attribute_as_java_string(tag)?;
        if value.is_null() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" because \"attrValue\" is null".into()));
        }
        Self::getBytes(read.env, &value)
    }

    fn collectOutputStats(&mut self, read: &mut ReadData, header: &JObject) -> HtsResult<()> {
        if let Some(tag) = &self.aqArgs.outputQualityAttribute {
            let attr = read.attribute_as_java_string(tag)?;
            if !attr.is_null() {
                for q in Self::getBytes(read.env, &attr)? {
                    let value = Self::fastqToPhred(read.env, q)
                        .at(read.env, site("collectOutputStats", 144))?;
                    self.outputBQStats.addInt(read.env, value)?;
                }
            }
        } else {
            for q in read.getBaseQualitiesNoCopy()? {
                self.outputBQStats.addInt(read.env, q as i8 as i32)?;
            }
        }
        let (order, _) = self
            .flowOrder(read, header)
            .at(read.env, site("collectOutputStats", 152))?;
        let order = Self::getBytes(read.env, order.as_obj())?;
        let bases = read.getBasesNoCopy()?;
        let mut sumP = vec![0.0; bases.len()];
        for i in 0..4 {
            let altBase = *order.get(i).ok_or_else(|| {
                site("collectOutputStats", 156).native(bounds(i as i32, order.len()))
            })?;
            let tag = Self::attrNameForNonCalledBase(read.env, altBase as i8 as u16)?;
            let values =
                Self::attributeBytes(read, &tag).at(read.env, site("collectOutputStats", 159))?;
            for (ofs, q) in values.into_iter().enumerate() {
                let base = *bases.get(ofs).ok_or_else(|| {
                    site("collectOutputStats", 160).native(bounds(ofs as i32, bases.len()))
                })?;
                let (stats, line) = if base != altBase {
                    (&mut self.outputQAltStats, 161)
                } else {
                    (&mut self.outputQCalledStats, 163)
                };
                let value = f64::from(
                    Self::fastqToPhred(read.env, q)
                        .at(read.env, site("collectOutputStats", line))?,
                );
                stats.addInt(read.env, value as i32)?;
                sumP[ofs] += Self::pow10(read.env, value / -10.0)?;
            }
        }
        for value in sumP {
            self.outputSumPStats.add(read.env, value)?;
        }
        Ok(())
    }

    fn wrapIo(env: &mut JNIEnv, error: Failure, caller: Site) -> HtsResult<Failure> {
        if !env.exception_check()? {
            return Ok(error);
        }
        let cause = env.exception_occurred()?;
        env.exception_clear()?;
        if env.is_instance_of(&cause, "java/io/IOException")? {
            crate::gatk_exception::GATKException::new(String::new()).raise(env, &cause, caller)
        } else {
            env.throw(cause)?;
            Ok(error)
        }
    }

    fn dumpOutputRead(
        &mut self,
        read: &mut ReadData,
        header: &JObject,
        fname: &str,
    ) -> HtsResult<()> {
        use crate::flow_based_read::{FLOW_MATRIX_T0_TAG_NAME, FLOW_MATRIX_TAG_NAME};
        crate::logging_utils::log(
            read.env,
            OWNER,
            "info",
            &format!("dumping read into: {fname}"),
        )?;
        let name = read.env.new_string(fname)?;
        let pw = match read
            .env
            .new_object(
                "java/io/PrintWriter",
                "(Ljava/lang/String;)V",
                &[(&name).into()],
            )
            .at_pending(read.env, site("dumpOutputRead", 182))
        {
            Ok(pw) => pw,
            Err(e) => return Err(Self::wrapIo(read.env, e, site("dumpOutputRead", 250))?),
        };
        let mut hdr = String::from("pos,base,qual,tp,t0,bq");
        let (order, _) = self
            .flowOrder(read, header)
            .at(read.env, site("dumpOutputRead", 187))?;
        let mut tags = Vec::with_capacity(4);
        for i in 0..4 {
            let (base, tag) = Self::attrAt(read.env, order.as_obj(), i)
                .at(read.env, site("dumpOutputRead", 190))?;
            hdr.push(',');
            hdr.push_str(&tag);
            tags.push((base, tag));
        }
        hdr.push_str(",qCalled");
        let hdr = read.env.new_string(hdr)?;
        invoke!(
            read.env,
            &pw,
            "println",
            "(Ljava/lang/String;)V",
            &[(&hdr).into()]
        )?;
        let bases = read.getBasesNoCopy()?;
        let quals = read.getBaseQualitiesNoCopy()?;
        let tp = read
            .getAttributeAsByteArray(FLOW_MATRIX_TAG_NAME)
            .at(read.env, site("dumpOutputRead", 198))?;
        let t0 = read
            .getAttributeAsByteArray(FLOW_MATRIX_T0_TAG_NAME)
            .at(read.env, site("dumpOutputRead", 199))?;
        let bq = self
            .aqArgs
            .outputQualityAttribute
            .as_deref()
            .map(|tag| Self::attributeBytes(read, tag))
            .transpose()
            .at(read.env, site("dumpOutputRead", 201))?;
        let mut qX = Vec::with_capacity(4);
        for (_, tag) in &tags {
            qX.push(Self::attributeBytes(read, tag).at(read.env, site("dumpOutputRead", 205))?);
        }
        let line = read.env.new_object("java/util/LinkedList", "()V", &[])?;
        for (pos, &base) in bases.iter().enumerate() {
            read.env.with_local_frame(40,|env|->HtsResult<()>{
                let at=|v:&[u8],n|v.get(pos).copied().ok_or_else(||site("dumpOutputRead",n).native(bounds(pos as i32,v.len())));
                let missing=|name:&str,n|site("dumpOutputRead",n).native(Failure(3,format!("java.lang.NullPointerException: Cannot load from byte array because \"{name}\" is null")));
                invoke!(env,&line,"clear","()V",&[])?;
                let append=|env:&mut JNIEnv,v:i32|->HtsResult<()>{
                    let s=env.call_static_method("java/lang/Integer","toString","(I)Ljava/lang/String;",&[v.into()])?.l()?;
                    invoke!(env,&line,"add","(Ljava/lang/Object;)Z",&[(&s).into()])?;
                    Ok(())
                };
                append(env,pos as i32)?;
                let ch=env.call_static_method("java/lang/Character","toString","(I)Ljava/lang/String;",&[(base as i8 as i32).into()])?.l()?;
                invoke!(env,&line,"add","(Ljava/lang/Object;)Z",&[(&ch).into()])?;
                append(env,at(&quals,218)? as i8 as i32)?;
                append(env,at(tp.as_deref().ok_or_else(||missing("tp",221))?,221)? as i8 as i32)?;
                let q=Self::fastqToPhred(env,at(t0.as_deref().ok_or_else(||missing("t0",222))?,222)?)
                    .at(env,site("dumpOutputRead",222))?;
                append(env,q)?;
                if let Some(bq)=&bq{
                    let q=Self::fastqToPhred(env,at(bq,224)?).at(env,site("dumpOutputRead",224))?;
                    append(env,q)?;
                }
                let mut called=-1;
                for ((letter,_),row) in tags.iter().zip(&qX){
                    let q=Self::fastqToPhred(env,at(row,230)?).at(env,site("dumpOutputRead",230))?;
                    append(env,q)?;
                    if base as i8 as i32==i32::from(*letter){called=q;}
                }
                append(env,called)?;
                let row=env.call_static_method("org/apache/commons/lang3/StringUtils","join","(Ljava/lang/Iterable;C)Ljava/lang/String;",&[(&line).into(),jni::objects::JValue::Char(u16::from(b','))])?.l()?;
                invoke!(env,&pw,"println","(Ljava/lang/String;)V",&[(&row).into()])?;
                Ok(())
            })?;
        }
        invoke!(read.env, &pw, "close", "()V", &[])?;
        Ok(())
    }

    pub(crate) fn apply(&mut self, read: &mut ReadData, header: &JObject) -> HtsResult<bool> {
        if (read.flags() & 0x800 != 0 && !self.aqArgs.keepSupplementaryAlignments)
            || (read.flags() & 0x200 != 0 && !self.aqArgs.includeQcFailedReads)
        {
            return Ok(false);
        }
        if self.aqArgs.debugCollectStatsInto.is_some() {
            self.collectInputStats(read)
                .at(read.env, site("apply", 116))?;
        }
        self.addBaseQuality(read, header)
            .at(read.env, site("apply", 120))?;
        if self.aqArgs.debugCollectStatsInto.is_some() {
            self.collectOutputStats(read, header)
                .at(read.env, site("apply", 124))?;
            if !self.aqArgs.debugReadName.is_empty() {
                let name = invoke!(
                    read.env,
                    &read.obj,
                    "getReadName",
                    "()Ljava/lang/String;",
                    &[]
                )?
                .l()?;
                for target in &self.aqArgs.debugReadName {
                    let tag = read.env.new_string(target)?;
                    if invoke!(
                        read.env,
                        &tag,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[(&name).into()]
                    )?
                    .z()?
                    {
                        let prefix = self
                            .aqArgs
                            .debugCollectStatsInto
                            .as_deref()
                            .unwrap_or_default();
                        let fname = format!("{prefix}.{target}.csv");
                        self.dumpOutputRead(read, header, &fname)
                            .at(read.env, site("apply", 126))?;
                        break;
                    }
                }
            }
        }
        Ok(true)
    }

    pub fn printStats(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let Some(prefix) = &self.aqArgs.debugCollectStatsInto else {
            return Ok(());
        };
        for (stats, name, line) in [
            (&self.inputQualStats, "inputQual", 256),
            (&self.outputBQStats, "outputBQ", 257),
            (&self.outputQAltStats, "outputQAlt", 258),
            (&self.outputQCalledStats, "outputQCalled", 259),
            (&self.outputSumPStats, "outputSumP", 260),
        ] {
            let path = format!("{prefix}.{name}.csv");
            if let Err(e) = stats
                .csvWrite(env, &path)
                .at(env, site("printStats", line))
                .at(env, site("closeTool", 95))
            {
                return Err(Self::wrapIo(env, e, site("closeTool", 97))?);
            }
        }
        Ok(())
    }
}
