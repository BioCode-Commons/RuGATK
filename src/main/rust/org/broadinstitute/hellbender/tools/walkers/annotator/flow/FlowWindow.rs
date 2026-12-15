//! Reference-dependent FlowAnnotatorBase methods. Without read likelihoods
//! the flow order is selected from the annotation arguments or GATK's default.
use super::{FlowAnnotatorBase, LocalContext};
use crate::{
    allele_subsetting_utils::AlleleConstants,
    annotation_values::{empty_map, put, string_key},
    flow_based_key_codec::baseArrayToKey,
    gatk_vcf_constants as keys,
    instance_method::invoke,
    reference_context::ReferenceContext,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};
use std::{collections::BTreeMap, sync::Mutex};

#[path = "CycleSkipStatus.rs"]
mod cycle_skip_status;
#[path = "GcContent.rs"]
mod gc_content;
#[path = "HmerIndelLength.rs"]
mod hmer_indel_length;
#[path = "HmerIndelNuc.rs"]
mod hmer_indel_nuc;
#[path = "HmerMotifs.rs"]
mod hmer_motifs;
#[path = "VariantType.rs"]
mod variant_type;

pub(crate) fn getKeyNames(name: &str) -> Option<&'static [&'static str]> {
    Some(match name {
        "CycleSkipStatus" => cycle_skip_status::getKeyNames(),
        "GcContent" => gc_content::getKeyNames(),
        "HmerIndelLength" => hmer_indel_length::getKeyNames(),
        "HmerIndelNuc" => hmer_indel_nuc::getKeyNames(),
        "HmerMotifs" => hmer_motifs::getKeyNames(),
        "VariantType" => variant_type::getKeyNames(),
        _ => return None,
    })
}

pub(super) fn isActualFlowOrderRequired(name: &str) -> bool {
    name == "CycleSkipStatus" && cycle_skip_status::isActualFlowOrderRequired()
}

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.flow.FlowAnnotatorBase";
const MOTIF_SIZE: usize = 5;
const GC_CONTENT_SIZE: usize = 10;

#[derive(Default)]
pub struct FlowAnnotations(BTreeMap<&'static str, Mutex<FlowAnnotatorBase>>);

impl FlowAnnotations {
    pub fn new(order: &[String], names: impl Iterator<Item = &'static str>) -> Self {
        let mut result = Self::default();
        for name in names {
            if getKeyNames(name).is_some() {
                let mut instance = FlowAnnotatorBase::default();
                instance.setFlowOrder(order);
                result.0.insert(name, Mutex::new(instance));
            }
        }
        result
    }
    pub fn contains(&self, name: &str) -> bool {
        self.0.contains_key(name)
    }

    pub fn annotate<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &str,
        reference: &mut ReferenceContext<'_, 'j>,
        vc: &JObject,
    ) -> HtsResult<JObject<'j>> {
        crate::utils::nonNull(vc)?;
        if !reference.hasBackingDataSource() {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: -R (reference) argument must be provided".into(),
            ));
        }
        let instance = self
            .0
            .get(name)
            .ok_or_else(|| Failure(3, format!("Unknown flow annotation: {name}")))?;
        let mut instance = instance
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let window = reference
            .getWindow()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException: window is null".into()))?
            .getStart();
        // Keep the cached reference in the caller's frame, not the per-annotation frame.
        let bases = reference.getBases(env)?;
        let bases = env.auto_local(bases);
        env.with_local_frame_returning_local(32, |env| {
            let seq = env.convert_byte_array(&*bases)?;
            let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
            let context = Window {
                sequence: &seq,
                window,
                start,
                vc,
            };
            match name {
                "CycleSkipStatus" => cycle_skip_status::annotate(&mut instance, env, &context),
                "GcContent" => gc_content::annotate(&mut instance, env, &context),
                "HmerIndelNuc" | "HmerIndelLength" => {
                    hmer_indel_length::annotate(&mut instance, env, &context, name)
                }
                "HmerMotifs" => hmer_motifs::annotate(&mut instance, env, &context),
                "VariantType" => variant_type::annotate(&mut instance, env, &context),
                _ => Err(Failure(3, format!("Unknown flow annotation: {name}"))),
            }
        })
    }
}

struct Window<'a, 'b> {
    sequence: &'a [u8],
    window: i32,
    start: i32,
    vc: &'a JObject<'b>,
}
impl Window<'_, '_> {
    fn motif(&self, start: i32, n: usize) -> Option<&[u8]> {
        let index = usize::try_from(start.wrapping_sub(self.window)).ok()?;
        self.sequence.get(index..index + n)
    }
    fn before(&self) -> HtsResult<u8> {
        let i = self.start.wrapping_sub(1).wrapping_sub(self.window);
        if i < 0 {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: the index cannot be negative: {i}"),
            ));
        }
        self.sequence.get(i as usize).copied().ok_or_else(||Failure(3,format!("java.lang.IllegalArgumentException: the index points past the last element of the collection or array: {i} > {}",self.sequence.len() as i64-1)))
    }
    fn getReferenceHmerPlus(&self, index: i32) -> Option<&[u8]> {
        let after = self.sequence.get(index as usize..)?;
        let first = after.first()?;
        let n = after.iter().take_while(|b| *b == first).count();
        Some(&after[..after.len().min(n + MOTIF_SIZE)])
    }
    fn contig(&self, env: &mut JNIEnv) -> HtsResult<String> {
        text(env, self.vc, "getContig")
    }
}

#[derive(Default)]
struct Alt {
    bases: Vec<u8>,
    length: i32,
    special: bool,
    hmer: i32,
    nuc: Option<String>,
    left: Option<String>,
    right: Option<String>,
    css: Option<String>,
}
struct Alleles {
    reference: Vec<u8>,
    alt: Vec<Alt>,
    hasHmer: bool,
    hasLeft: bool,
    hasRight: bool,
}

fn bases(env: &mut JNIEnv, a: &JObject) -> HtsResult<Vec<u8>> {
    let b = JByteArray::from(invoke!(env, a, "getBases", "()[B", &[])?.l()?);
    let b = env.auto_local(b);
    Ok(env.convert_byte_array(&*b)?)
}

impl Alleles {
    fn new(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Self> {
        let constants = AlleleConstants::new(env)?;
        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let reference = bases(env, &reference)?;
        let list = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        let n = invoke!(env, &list, "size", "()I", &[])?.i()?;
        let mut alt = Vec::with_capacity(n as usize);
        for i in 0..n {
            let a = invoke!(env, &list, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let a = env.auto_local(a);
            let special = invoke!(
                env,
                &*a,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[constants.span_del().into()]
            )?
            .z()?
                || invoke!(
                    env,
                    &*a,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[constants.non_ref().into()]
                )?
                .z()?;
            let length = invoke!(env, &*a, "length", "()I", &[])?.i()?;
            let bases = if special { Vec::new() } else { bases(env, &a)? };
            alt.push(Alt {
                bases,
                length,
                special,
                ..Default::default()
            });
        }
        Ok(Self {
            reference,
            alt,
            hasHmer: false,
            hasLeft: false,
            hasRight: false,
        })
    }
    fn variantType(&self) -> &'static str {
        let regular = || self.alt.iter().filter(|a| !a.special);
        if regular().all(|a| a.length as usize == self.reference.len()) {
            return "snp";
        }
        if self.hasHmer && regular().all(|a| a.hmer != 0) {
            "h-indel"
        } else {
            "non-h-indel"
        }
    }

    fn cycleSkip(&mut self, order: &str) -> HtsResult<()> {
        for a in &mut self.alt {
            let status = if a.special || a.length as usize != self.reference.len() {
                "NA"
            } else {
                let left = a.left.as_deref().ok_or_else(|| missing("leftMotif"))?;
                // isHmerIndel initializes the list even when getRightMotif
                // cannot fill it. Java concatenates a null element as "null",
                // whereas dereferencing an absent list throws before encoding.
                if !self.hasHmer {
                    return Err(missing("rightMotif"));
                }
                let right = a.right.as_deref().unwrap_or("null");
                let key = |bases: &[u8]| {
                    baseArrayToKey(&[left.as_bytes(), bases, right.as_bytes()].concat(), order)
                };
                let r = key(&self.reference)?;
                let t = key(&a.bases)?;
                if r.len() != t.len() {
                    "cycle-skip"
                } else if r.iter().zip(&t).any(|(&x, &y)| (x == 0) ^ (y == 0)) {
                    "possible-cycle-skip"
                } else {
                    "non-skip"
                }
            };
            a.css = Some(status.into());
        }
        Ok(())
    }

    fn asAttributes<'j>(&self, env: &mut JNIEnv<'j>, keys: &[&str]) -> HtsResult<JObject<'j>> {
        let map = env.new_object("java/util/HashMap", "()V", &[])?;
        for &key in keys {
            if (key == keys::FLOW_LEFT_MOTIF && !self.hasLeft)
                || (key == keys::FLOW_RIGHT_MOTIF && !self.hasRight)
            {
                continue;
            }
            let values = env.new_object("java/util/LinkedList", "()V", &[])?;
            for a in &self.alt {
                let item = if key == keys::FLOW_HMER_INDEL_LENGTH {
                    env.call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[a.hmer.into()],
                    )?
                    .l()?
                } else {
                    let s = match key {
                        keys::FLOW_HMER_INDEL_NUC => &a.nuc,
                        keys::FLOW_LEFT_MOTIF => &a.left,
                        keys::FLOW_RIGHT_MOTIF => &a.right,
                        _ => &a.css,
                    };
                    if let Some(s) = s {
                        env.new_string(s)?.into()
                    } else {
                        JObject::null()
                    }
                };
                let item = env.auto_local(item);
                invoke!(
                    env,
                    &values,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*item).into()]
                )?
                .z()?;
            }
            put(env, &map, key, &values)?;
        }
        Ok(map)
    }
}

fn missing(field: &str) -> Failure {
    Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"java.util.List.get(int)\" because \"localContext.{field}\" is null"))
}

impl FlowAnnotatorBase {
    fn warn(&mut self, env: &mut JNIEnv, message: &str) -> HtsResult<()> {
        if !self.warnedMissingOrder {
            crate::logging_utils::log(env, OWNER, "warn", message)?;
            self.warnedMissingOrder = true;
        }
        Ok(())
    }

    fn gcContent<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        ctx: &Window,
        key: &str,
    ) -> HtsResult<JObject<'j>> {
        let map = env.new_object("java/util/HashMap", "()V", &[])?;
        if let Some(seq) = ctx.motif(ctx.start.wrapping_sub(4), GC_CONTENT_SIZE) {
            let count = seq.iter().filter(|&&b| b == b'G' || b == b'C').count();
            let value = (count as f32) / (GC_CONTENT_SIZE as f32);
            let x = env
                .call_static_method(
                    "java/lang/Float",
                    "valueOf",
                    "(F)Ljava/lang/Float;",
                    &[value.into()],
                )?
                .l()?;
            put(env, &map, key, &x)?;
        } else {
            let c = ctx.contig(env)?;
            self.warn(env,&format!("gcContent will not be calculated at position {c}:{} because the variant is too close to the edge of the chromosome",ctx.start))?;
        }
        Ok(map)
    }

    fn getLeftMotif(
        &mut self,
        env: &mut JNIEnv,
        ctx: &Window,
        data: &mut Alleles,
    ) -> HtsResult<()> {
        for a in &mut data.alt {
            let Some(left) = ctx.motif(ctx.start.wrapping_sub(5), MOTIF_SIZE) else {
                let c = ctx.contig(env)?;
                return self.warn(env,&format!("Failed to get motif from reference, probably because the variant is very close to the start of the chromosome. LeftMotif annotation will not be calculated. Variant position: {c}:{}",ctx.start));
            };
            let mut motif = left.to_vec();
            if a.length as usize != data.reference.len() {
                motif.remove(0);
                let first = data.reference.first().ok_or_else(|| {
                    Failure(
                        3,
                        "java.lang.StringIndexOutOfBoundsException: begin 0, end 1, length 0"
                            .into(),
                    )
                })?;
                motif.push(*first);
            }
            a.left = Some(String::from_utf8_lossy(&motif).into_owned());
        }
        data.hasLeft = true;
        Ok(())
    }

    fn getRightMotif(
        &mut self,
        env: &mut JNIEnv,
        ctx: &Window,
        data: &mut Alleles,
    ) -> HtsResult<()> {
        let Some(right) = ctx.motif(
            ctx.start.wrapping_add(data.reference.len() as i32),
            MOTIF_SIZE,
        ) else {
            let c = ctx.contig(env)?;
            return self.warn(env,&format!("Failed to get motif from reference, probably because the variant is close to the end of the chromosome. RightMotif annotation will not be calculated. Variant position: {c}:{}",ctx.start));
        };
        if !data.hasHmer {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.util.List.size()\" because \"localContext.rightMotif\" is null".into()));
        }
        for a in &mut data.alt {
            if a.right.is_none() {
                a.right = Some(String::from_utf8_lossy(right).into_owned());
            }
        }
        data.hasRight = true;
        Ok(())
    }

    fn annotateHmer(
        &mut self,
        env: &mut JNIEnv,
        ctx: &Window,
        data: &mut Alleles,
        name: &str,
    ) -> HtsResult<()> {
        let mut local = LocalContext {
            generateAnnotation: true,
        };
        // Flow order is established at the first alternate, even for a symbolic allele.
        let order = if data.alt.is_empty() {
            String::new()
        } else {
            self.establishFlowOrder(env, name, &mut local, None)?
                .to_owned()
        };
        self.isHmerIndel(env, ctx, data, &order)
    }

    fn isHmerIndel(
        &mut self,
        env: &mut JNIEnv,
        ctx: &Window,
        data: &mut Alleles,
        order: &str,
    ) -> HtsResult<()> {
        for a in &mut data.alt {
            if a.special {
                continue;
            }
            let before = ctx.before()?;
            let end = invoke!(env, ctx.vc, "getEnd", "()I", &[])?.i()?;
            let index = end.wrapping_add(1).wrapping_sub(ctx.window);
            let Some(after) = ctx.getReferenceHmerPlus(index) else {
                let c = ctx.contig(env)?;
                return self.warn(env,&format!("Failed to get hmer from reference, too close to the edge. Position: {c}:{index}"));
            };
            let refHap = [&[before][..], data.reference.as_slice(), after].concat();
            let altHap = [&[before][..], a.bases.as_slice(), after].concat();
            let r = baseArrayToKey(&refHap, order)?;
            let t = baseArrayToKey(&altHap, order)?;
            if r.len() != t.len() {
                continue;
            }
            let mut diffs = r.iter().zip(&t).enumerate().filter(|(_, (r, t))| r != t);
            let Some((idx, (&x, &y))) = diffs.next() else {
                continue;
            };
            if diffs.next().is_some() || x.max(y) == 0 {
                continue;
            }
            a.hmer = x.max(y);
            let nuc = order.as_bytes()[idx % order.encode_utf16().count()];
            a.nuc = char::from_u32(u32::from(nuc as i8 as u16)).map(|c| c.to_string());
            if a.length as usize != data.reference.len() {
                let pos = r[..=idx].iter().sum::<i32>() as usize;
                a.right = Some(
                    String::from_utf8_lossy(&refHap[pos..refHap.len().min(pos + MOTIF_SIZE)])
                        .into_owned(),
                );
            }
        }
        data.hasHmer = true;
        Ok(())
    }
}
