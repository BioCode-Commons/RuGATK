//! Flow-space read-group metadata and clipping.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};

pub fn findLeftClipping(baseClipping: i32, flow2base: &[i32], key: &[i32]) -> HtsResult<[i32; 2]> {
    if baseClipping == 0 {
        return Ok([0, 0]);
    }
    // The Java loop keeps stopClip at zero when no flow spans the boundary.
    let mut stopClip = 0;
    for (i, &base) in flow2base.iter().enumerate() {
        let count = key.get(i).ok_or_else(|| bounds(i, key.len()))?;
        if base.wrapping_add(*count) >= baseClipping {
            stopClip = i;
            break;
        }
    }
    let base = flow2base
        .get(stopClip)
        .ok_or_else(|| bounds(stopClip, flow2base.len()))?;
    let hmerClipped = baseClipping.wrapping_sub(*base).wrapping_sub(1);
    Ok([stopClip as i32, hmerClipped])
}

pub fn findRightClipping(
    baseClipping: i32,
    rFlow2Base: &[i32],
    rKey: &[i32],
) -> HtsResult<[i32; 2]> {
    // The caller has already reversed the key and built its own prefix indices.
    findLeftClipping(baseClipping, rFlow2Base, rKey)
}

fn bounds(index: usize, length: usize) -> Failure {
    Failure(
        3,
        format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"),
    )
}

use crate::{
    flow_based_read::{MAX_CLASS, MAX_CLASS_READ_GROUP_TAG},
    java_stack_trace::{AtJavaSite, Site},
    ngs_platform::NGSPlatform,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

const INFO: &str = "org.broadinstitute.hellbender.utils.read.FlowBasedReadUtils$ReadGroupInfo";

pub struct ReadGroupInfo {
    pub flowOrder: Option<GlobalRef>,
    pub maxClass: i32,
    pub isFlowPlatform: bool,
    reversedFlowOrder: Option<GlobalRef>,
}

impl ReadGroupInfo {
    pub fn new(env: &mut JNIEnv, readGroup: &JObject) -> HtsResult<Self> {
        let site = |line| Site::new(INFO, "<init>", "FlowBasedReadUtils.java", line);
        if readGroup.is_null() {
            return Err(Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getPlatform()\" because \"readGroup\" is null".into()).at_runtime(&[site(60)]));
        }
        fn get<'j>(
            env: &mut JNIEnv<'j>,
            group: &JObject,
            method: &str,
            line: i32,
        ) -> HtsResult<JObject<'j>> {
            let site = Site::new(INFO, "<init>", "FlowBasedReadUtils.java", line);
            Ok(env
                .call_method(group, method, "()Ljava/lang/String;", &[])
                .at_pending(env, site)?
                .l()?)
        }
        env.with_local_frame(24, |env| {
            let platform = |env: &mut JNIEnv, line| {
                let pl = get(env, readGroup, "getPlatform", line)?;
                NGSPlatform::fromReadGroupPL(env, &pl).at_pending(env, site(line))
            };
            // Keep the successive virtual calls. LS454 may identify older Ultima reads
            // without FO. ION_TORRENT is not selected by this constructor.
            let isFlowPlatform = if get(env, readGroup, "getPlatform", 60)?.is_null()
                || platform(env, 62)? == NGSPlatform::UNKNOWN
            {
                false
            } else if platform(env, 64)? == NGSPlatform::LS454 {
                true
            } else if platform(env, 67)? == NGSPlatform::ULTIMA {
                if get(env, readGroup, "getFlowOrder", 68)?.is_null() {
                    let prefix =
                        env.new_string("Malformed Ultima read group identified, aborting: ")?;
                    let text = env
                        .call_static_method(
                            "java/lang/String",
                            "valueOf",
                            "(Ljava/lang/Object;)Ljava/lang/String;",
                            &[readGroup.into()],
                        )
                        .at_pending(env, site(71))?
                        .l()?;
                    let message = env
                        .call_method(
                            &prefix,
                            "concat",
                            "(Ljava/lang/String;)Ljava/lang/String;",
                            &[(&text).into()],
                        )?
                        .l()?;
                    let ex = env.new_object(
                        "java/lang/RuntimeException",
                        "(Ljava/lang/String;)V",
                        &[(&message).into()],
                    )?;
                    let value = crate::reference_types::text(env, &ex, "toString")?;
                    return Err(Failure(3, value).at_runtime(&[site(71)]));
                }
                true
            } else {
                false
            };
            let (flowOrder, maxClass) = if isFlowPlatform {
                let order = get(env, readGroup, "getFlowOrder", 78)?;
                let key = env.new_string(MAX_CLASS_READ_GROUP_TAG)?;
                let mc = env
                    .call_method(
                        readGroup,
                        "getAttribute",
                        "(Ljava/lang/String;)Ljava/lang/String;",
                        &[(&key).into()],
                    )
                    .at_pending(env, site(79))?
                    .l()?;
                let max = if mc.is_null() {
                    MAX_CLASS
                } else {
                    env.call_static_method(
                        "java/lang/Integer",
                        "parseInt",
                        "(Ljava/lang/String;)I",
                        &[(&mc).into()],
                    )
                    .at_pending(env, site(80))?
                    .i()?
                };
                let order = if order.is_null() {
                    None
                } else {
                    Some(env.new_global_ref(order)?)
                };
                (order, max)
            } else {
                (None, 0)
            };
            Ok(Self {
                flowOrder,
                maxClass,
                isFlowPlatform,
                reversedFlowOrder: None,
            })
        })
    }

    pub fn getReversedFlowOrder(&mut self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        if self.reversedFlowOrder.is_none() {
            let null = JObject::null();
            let order = match &self.flowOrder {
                Some(value) => value.as_obj(),
                None => &null,
            };
            let reversed = env
                .call_static_method(
                    "htsjdk/samtools/util/SequenceUtil",
                    "reverseComplement",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[order.into()],
                )
                .at_pending(
                    env,
                    Site::new(INFO, "getReversedFlowOrder", "FlowBasedReadUtils.java", 89),
                )?
                .l()?;
            if !reversed.is_null() {
                self.reversedFlowOrder = Some(env.new_global_ref(&reversed)?);
                env.delete_local_ref(reversed)?;
            }
        }
        Ok(self.reversedFlowOrder.clone())
    }
}

pub fn hasFlowTags(env: &mut JNIEnv, record: &JObject) -> HtsResult<bool> {
    use crate::flow_based_read::{
        FLOW_MATRiX_OLD_TAG_KR, FLOW_MATRiX_OLD_TAG_TI, FLOW_MATRIX_TAG_NAME,
    };
    for tag in [
        FLOW_MATRIX_TAG_NAME,
        FLOW_MATRiX_OLD_TAG_KR,
        FLOW_MATRiX_OLD_TAG_TI,
    ] {
        if hasAttribute(env, record, tag)? {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(crate) fn hasAttribute(env: &mut JNIEnv, record: &JObject, tag: &str) -> HtsResult<bool> {
    use crate::instance_method::invoke;
    let name = env.auto_local(env.new_string(tag)?);
    Ok(invoke!(
        env,
        record,
        "hasAttribute",
        "(Ljava/lang/String;)Z",
        &[(&*name).into()]
    )?
    .z()?)
}

pub fn getFlowMatrixModsInstructions(
    env: &mut JNIEnv,
    flowMatrixMods: Option<&JObject>,
    maxHmer: i32,
) -> HtsResult<Option<Vec<i32>>> {
    use crate::instance_method::invoke;
    use jni::objects::JObjectArray;
    let Some(mods) = flowMatrixMods.filter(|o| !o.is_null()) else {
        return Ok(None);
    };
    let size = maxHmer.wrapping_add(1);
    let mut instructions = vec![
        0;
        usize::try_from(size).map_err(|_| {
            Failure(3, format!("java.lang.NegativeArraySizeException: {size}"))
        })?
    ];
    env.with_local_frame(12, |env| {
        let comma = env.new_string(",")?;
        let tokens = JObjectArray::from(
            invoke!(
                env,
                mods,
                "split",
                "(Ljava/lang/String;)[Ljava/lang/String;",
                &[(&comma).into()]
            )?
            .l()?,
        );
        let count = env.get_array_length(&tokens)?;
        let integer = env.find_class("java/lang/Integer")?;
        let parse = |env: &mut JNIEnv, i: i32| -> HtsResult<i32> {
            let token = env.get_object_array_element(&tokens, i)?;
            let token = env.auto_local(token);
            Ok(env
                .call_static_method(
                    &integer,
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&*token).into()],
                )?
                .i()?)
        };
        let site = |line| Site::new(
            UTILS,
            "getFlowMatrixModsInstructions",
            "FlowBasedReadUtils.java",
            line,
        );
        for i in (0..count - 1).step_by(2) {
            let hmer = parse(env, i).at(env, site(424))?;
            crate::byte_array_iterator::validIndex(hmer, size).map_err(|e| {
                let index = Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "validIndex",
                    "Utils.java",
                    if hmer < 0 { 771 } else { 773 },
                );
                e.at_runtime(&[index, site(424)])
            })?;
            instructions[hmer as usize] = parse(env, i + 1).at(env, site(425))?;
        }
        Ok(Some(instructions))
    })
}

// Reuse the read-group information in this traversal. Use the JDK's equality for IDs.
#[derive(Default)]
pub struct ReadGroupCache {
    entries: Vec<(GlobalRef, ReadGroupInfo)>,
}

const UTILS: &str = "org.broadinstitute.hellbender.utils.read.FlowBasedReadUtils";

impl ReadGroupCache {
    pub fn getReadGroupInfo(
        &mut self,
        env: &mut JNIEnv,
        hdr: &JObject,
        read: &JObject,
    ) -> HtsResult<&ReadGroupInfo> {
        use crate::instance_method::invoke;
        let site = |n| Site::new(UTILS, "getReadGroupInfo", "FlowBasedReadUtils.java", n);
        let index = env.with_local_frame(28, |env| -> HtsResult<usize> {
            if !hasFlowTags(env, read)? {
                let id = crate::gatk_read::commonToString(env, read)?;
                let message: String = env.get_string(&id)?.into();
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalArgumentException: read must be flow based: {message}"
                    ),
                )
                .at_runtime(&[site(197)]));
            }
            let rg = env.new_string("RG")?;
            let name = invoke!(
                env,
                read,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&rg).into()]
            )?
            .l()?;
            if name.is_null() {
                let utils = |n| {
                    Site::new(
                        "org.broadinstitute.hellbender.utils.Utils",
                        "nonNull",
                        "Utils.java",
                        n,
                    )
                };
                return Err(Failure(
                    3,
                    "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
                )
                .at_runtime(&[utils(643), utils(631), site(201)]));
            }
            for (i, (key, _)) in self.entries.iter().enumerate() {
                if invoke!(
                    env,
                    &name,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[key.as_obj().into()]
                )?
                .z()?
                {
                    return Ok(i);
                }
            }
            let group = invoke!(
                env,
                hdr,
                "getReadGroup",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMReadGroupRecord;",
                &[(&name).into()]
            )?
            .l()?;
            let info = ReadGroupInfo::new(env, &group).map_err(|e| e.at_runtime(&[site(204)]))?;
            self.entries.push((env.new_global_ref(name)?, info));
            Ok(self.entries.len() - 1)
        })?;
        Ok(&self.entries[index].1)
    }

    #[cfg(feature = "jdk-math")]
    pub(crate) fn sampleFlowOrder(
        &mut self,
        env: &mut JNIEnv,
        hdr: &JObject,
        reads: &[GlobalRef],
        fbargs: &crate::flow_based_argument_collection::FlowBasedArgumentCollection,
        site: impl Fn(i32) -> Site,
        line: i32,
    ) -> HtsResult<(String, i32)> {
        if let Some(read) = reads.first() {
            let info = self
                .getReadGroupInfo(env, hdr, read.as_obj())
                .map_err(|e| e.at_runtime(&[site(line)]))?;
            let order=info.flowOrder.as_ref().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"String.substring(int, int)\" because \"rgInfo.flowOrder\" is null".into()).at_runtime(&[site(line+3)]))?;
            Ok((
                flowOrderPrefix(
                    env,
                    order.as_obj(),
                    fbargs.flowOrderCycleLength,
                    site(line + 3),
                )?,
                info.maxClass,
            ))
        } else {
            let first = findFirstUsableFlowOrder(env, hdr, fbargs).at(env, site(line + 4))?;
            Ok((first, 0))
        }
    }
}

fn flowOrderPrefix(
    env: &mut JNIEnv,
    order: &JObject,
    length: i32,
    site: Site,
) -> HtsResult<String> {
    use jni::objects::JString;
    let part = env
        .call_method(
            order,
            "substring",
            "(II)Ljava/lang/String;",
            &[0.into(), length.into()],
        )
        .at_pending(env, site)?
        .l()?;
    let part = env.auto_local(JString::from(part));
    let text: String = env.get_string(&part)?.into();
    Ok(text)
}

pub fn findFirstUsableFlowOrder(
    env: &mut JNIEnv,
    hdr: &JObject,
    fbargs: &crate::flow_based_argument_collection::FlowBasedArgumentCollection,
) -> HtsResult<String> {
    use crate::instance_method::invoke;
    let site = |n| {
        Site::new(
            UTILS,
            "findFirstUsableFlowOrder",
            "FlowBasedReadUtils.java",
            n,
        )
    };
    env.with_local_frame(12, |env|{
        let groups=invoke!(env,hdr,"getReadGroups","()Ljava/util/List;",&[])?.l()?;
        let it=invoke!(env,&groups,"iterator","()Ljava/util/Iterator;",&[])?.l()?;
        while invoke!(env,&it,"hasNext","()Z",&[])?.z()? {
            let group=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
            let group=env.auto_local(group);
            let order=invoke!(env,&group,"getFlowOrder","()Ljava/lang/String;",&[])?.l()?;
            let order=env.auto_local(order);
            if !order.is_null() && invoke!(env,&order,"length","()I",&[])?.i()?>=fbargs.flowOrderCycleLength{
                return flowOrderPrefix(env,&order,fbargs.flowOrderCycleLength,site(216));
            }
        }
        Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Unable to perform flow based operations without the flow order".into()).at_runtime(&[site(220)]))
    })
}

/// The GATK method operates on UTF-16 code units, including in the search
/// starting after the first base.
pub fn calcFlowOrderLength(env: &mut JNIEnv, flowOrder: &JObject) -> HtsResult<i32> {
    use crate::instance_method::invoke;
    let first = invoke!(env, flowOrder, "charAt", "(I)C", &[0.into()])
        .at(env, Site::new(UTILS, "calcFlowOrderLength", "FlowBasedReadUtils.java", 484))?
        .c()?;
    let i = invoke!(env, flowOrder, "indexOf", "(II)I", &[i32::from(first).into(), 1.into()])?.i()?;
    if i < 0 {
        Ok(invoke!(env, flowOrder, "length", "()I", &[])?.i()?)
    } else {
        Ok(i)
    }
}
