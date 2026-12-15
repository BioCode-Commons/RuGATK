//! Flow arguments shared by the enabled flow-based annotations.
#![allow(non_snake_case)]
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
        annotation == "CycleSkipStatus"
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
