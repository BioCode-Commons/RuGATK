//! Haplotype in flow space, with clipping indices for each orientation.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::CigarElement,
    flow_based_key_codec::{baseArrayToKeyBytes, getFlowToBase, getKeyToBase},
    flow_based_read_utils,
    haplotype::Haplotype,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};

pub struct FlowBasedHaplotype {
    allele: GlobalRef,
    key: Vec<i32>,
    rKey: Vec<i32>,
    flow2base: Vec<i32>,
    rFlow2Base: Vec<i32>,
    genomeLoc: Option<SimpleInterval>,
    cigar: Option<Vec<CigarElement>>,
    flowOrderArray: Vec<u8>,
}

impl FlowBasedHaplotype {
    pub fn new(env: &mut JNIEnv, sourceHaplotype: &Haplotype, flowOrder: &str) -> HtsResult<Self> {
        env.with_local_frame(16, |env| {
            let bases = sourceHaplotype.getBases();
            let data = env.byte_array_from_slice(bases)?;
            let allele = env.new_object(
                "htsjdk/variant/variantcontext/SimpleAllele",
                "([BZ)V",
                &[(&data).into(), sourceHaplotype.isReference().into()],
            )?;
            let order = env.new_string(flowOrder)?;
            let encoded = JByteArray::from(invoke!(env, &order, "getBytes", "()[B", &[])?.l()?);
            let key = baseArrayToKeyBytes(bases, flowOrder, &env.convert_byte_array(&encoded)?)?;
            let genomeLoc = sourceHaplotype.getGenomeLocation().cloned();
            let cigar = sourceHaplotype.getCigar().map(<[CigarElement]>::to_vec);
            let flow2base = getKeyToBase(&key)?;

            let n = key.len() as i32;
            let reversed = env.new_int_array(n)?;
            env.set_int_array_region(&reversed, 0, &key)?;
            env.call_static_method(
                "org/apache/commons/lang3/ArrayUtils",
                "reverse",
                "([I)V",
                &[(&reversed).into()],
            )?;
            let mut rKey = vec![0; key.len()];
            env.get_int_array_region(&reversed, 0, &mut rKey)?;
            let rFlow2Base = getKeyToBase(&rKey)?;
            let flowOrderArray = getFlowToBase(env, &order, n)?;
            Ok(Self {
                allele: env.new_global_ref(allele)?,
                key,
                rKey,
                flow2base,
                rFlow2Base,
                genomeLoc,
                cigar,
                flowOrderArray,
            })
        })
    }

    /// Inherited HTSJDK SimpleAllele operations use this same object.
    pub fn asAllele(&self) -> &JObject<'static> {
        self.allele.as_obj()
    }

    pub fn getKeyLength(&self) -> i32 {
        self.key.len() as i32
    }

    pub fn getKey(&self) -> &[i32] {
        &self.key
    }

    pub fn getStart(&self) -> HtsResult<i32> {
        Ok(self.location("getStart")?.getStart())
    }

    pub fn getEnd(&self) -> HtsResult<i32> {
        Ok(self.location("getEnd")?.getEnd())
    }

    pub fn getChr(&self) -> HtsResult<&str> {
        Ok(self.location("getContig")?.getContig())
    }

    fn location(&self, method: &str) -> HtsResult<&SimpleInterval> {
        self.genomeLoc.as_ref().ok_or_else(|| {
            Failure(3, format!(
                "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Locatable.{method}()\" because \"this.genomeLoc\" is null"
            ))
        })
    }

    pub fn getCigar(&self) -> Option<&[CigarElement]> {
        self.cigar.as_deref()
    }

    pub fn findLeftClipping(&self, baseClipping: i32) -> HtsResult<[i32; 2]> {
        flow_based_read_utils::findLeftClipping(baseClipping, &self.flow2base, &self.key)
    }

    pub fn findRightClipping(&self, baseClipping: i32) -> HtsResult<[i32; 2]> {
        flow_based_read_utils::findRightClipping(baseClipping, &self.rFlow2Base, &self.rKey)
    }

    pub fn getFlowOrderArray(&self) -> &[u8] {
        &self.flowOrderArray
    }
}
