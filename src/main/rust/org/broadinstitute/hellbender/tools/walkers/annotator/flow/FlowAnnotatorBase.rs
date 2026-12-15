//! Flow arguments shared by the enabled flow-based annotations.
#![allow(non_snake_case)]
#[path = "FlowWindow.rs"]
mod window;
pub use window::FlowAnnotations;
pub(crate) use window::getKeyNames;

pub(crate) const ANNOTATIONS: &[&str] = &[
    "HmerIndelLength",
    "HmerMotifs",
    "GcContent",
    "IndelLength",
    "VariantType",
    "IndelClassify",
    "HmerIndelNuc",
    "CycleSkipStatus",
];

#[derive(Default)]
pub struct FlowAnnotatorBase {
    flowOrder: Vec<String>,
    warnedMissingOrder: bool,
}
impl FlowAnnotatorBase {
    pub fn setFlowOrder(&mut self, flowOrder: &[String]) {
        self.flowOrder = flowOrder.to_vec();
    }
    pub fn flowOrder(&self) -> &[String] {
        &self.flowOrder
    }
}

use crate::reference_types::{Failure, HtsResult};
use jni::JNIEnv;

/// The part of the per-variant context consumed by flow-order selection.
pub struct LocalContext {
    pub generateAnnotation: bool,
}

/// Evidence from the first read in the first sample, if available.
pub enum FirstRead<'a> {
    FlowBasedRead(&'a str),
    ReadGroup(Option<&'a str>),
}

impl FlowAnnotatorBase {
    pub fn isActualFlowOrderRequired(annotation: &str) -> bool {
        window::isActualFlowOrderRequired(annotation)
    }

    pub fn establishFlowOrder<'a>(
        &'a mut self,
        env: &mut JNIEnv,
        annotation: &str,
        localContext: &mut LocalContext,
        firstRead: Option<FirstRead<'a>>,
    ) -> HtsResult<&'a str> {
        match firstRead {
            Some(FirstRead::FlowBasedRead(order)) => return Ok(order),
            Some(FirstRead::ReadGroup(group)) => {
                // The upstream read-group call has side effects, but its return
                // value is discarded before the global order is selected.
                self.establishReadGroupFlowOrder(env, annotation, localContext, group)?;
            }
            None => {}
        }
        self.establishReadGroupFlowOrder(env, annotation, localContext, None)
    }

    pub fn establishReadGroupFlowOrder(
        &mut self,
        env: &mut JNIEnv,
        annotation: &str,
        localContext: &mut LocalContext,
        readGroup: Option<&str>,
    ) -> HtsResult<&str> {
        for elem in &self.flowOrder {
            // String.split(":") drops trailing empty fields except on empty input.
            let order = elem.trim_end_matches(':');
            if order.is_empty() && !elem.is_empty() {
                return Err(Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .to_owned(),
                ));
            }
            let Some((group, value)) = order.split_once(':') else {
                return Ok(order);
            };
            if Some(group) == readGroup {
                return Ok(value.split(':').next().unwrap_or_default());
            }
        }
        if Self::isActualFlowOrderRequired(annotation) {
            localContext.generateAnnotation = false;
            if !self.warnedMissingOrder {
                crate::logging_utils::log(env,
                    "org.broadinstitute.hellbender.tools.walkers.annotator.flow.FlowAnnotatorBase",
                    "warn",
                    &format!("{annotation} annotation will not be calculated, no 'flow-order-for-annotations' argument provided"),
                )?;
                self.warnedMissingOrder = true;
            }
        }
        Ok("TGCA")
    }
}

use crate::{
    allele_subsetting_utils::AlleleConstants,
    annotation_values::{put, string_key},
    gatk_vcf_constants::{FLOW_INDEL_CLASSIFY, FLOW_INDEL_LENGTH},
    instance_method::invoke,
};
use jni::objects::JObject;

fn isSpecial(env: &mut JNIEnv, allele: &JObject, constants: &AlleleConstants) -> HtsResult<bool> {
    Ok(invoke!(
        env,
        allele,
        "equals",
        "(Ljava/lang/Object;)Z",
        &[constants.span_del().into()]
    )?
    .z()?
        || invoke!(
            env,
            allele,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[constants.non_ref().into()]
        )?
        .z()?)
}

pub struct IndelAttributes<'j> {
    pub indel: JObject<'j>,
    pub indelLength: JObject<'j>,
}
impl FlowAnnotatorBase {
    /// Both lists retain one entry for every alternate allele, including symbolic alleles.
    pub fn indelClassify<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<IndelAttributes<'j>> {
        let indel = env.new_object("java/util/LinkedList", "()V", &[])?;
        let indelLength = env.new_object("java/util/LinkedList", "()V", &[])?;
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let reference = invoke!(
                env,
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[]
            )?
            .l()?;
            let refLength = invoke!(env, &reference, "length", "()I", &[])?.i()?;
            let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let it = invoke!(env, &alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            let constants = AlleleConstants::new(env)?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let a = env.auto_local(a);
                if invoke!(env, &*a, "isReference", "()Z", &[])?.z()? {
                    continue;
                }
                let length = invoke!(env, &*a, "length", "()I", &[])?.i()?;
                let label = match refLength.cmp(&length) {
                    std::cmp::Ordering::Equal => "NA",
                    std::cmp::Ordering::Less => "ins",
                    std::cmp::Ordering::Greater => "del",
                };
                let label = string_key(env, label)?;
                let label = env.auto_local(label);
                invoke!(
                    env,
                    &indel,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*label).into()]
                )?
                .z()?;
                let delta = if !isSpecial(env, &a, &constants)? && length != refLength {
                    let delta = refLength.wrapping_sub(length).wrapping_abs();
                    env.call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[delta.into()],
                    )?
                    .l()?
                } else {
                    JObject::null()
                };
                let delta = env.auto_local(delta);
                invoke!(
                    env,
                    &indelLength,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*delta).into()]
                )?
                .z()?;
            }
            Ok(())
        })?;
        Ok(IndelAttributes { indel, indelLength })
    }
}

/// IndelLength inherits IndelClassify.annotate and selects a different result key.
pub fn annotateIndel<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    length: bool,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        crate::utils::nonNull(vc)?;
        let values = FlowAnnotatorBase::indelClassify(env, vc)?;
        let result = env.new_object("java/util/HashMap", "()V", &[])?;
        if length {
            put(env, &result, FLOW_INDEL_LENGTH, &values.indelLength)?;
        } else {
            put(env, &result, FLOW_INDEL_CLASSIFY, &values.indel)?;
        }
        Ok(result)
    })
}
