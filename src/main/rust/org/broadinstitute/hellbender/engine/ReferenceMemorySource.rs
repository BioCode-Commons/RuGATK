//! In-memory reference coordinates are relative to the supplied ReferenceBases.
#![allow(non_snake_case)]
use crate::{
    byte_array_iterator::{validIndex, ByteArrayIterator},
    reference_data_source::ReferenceDataSource,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases::ReferenceBases,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
pub struct ReferenceMemorySource {
    bases: ReferenceBases,
    sequenceDictionary: GlobalRef,
}
impl ReferenceMemorySource {
    pub fn new(
        env: &JNIEnv,
        bases: ReferenceBases,
        referenceSequenceDictionary: &JObject,
    ) -> HtsResult<Self> {
        Ok(Self {
            bases,
            sequenceDictionary: env.new_global_ref(referenceSequenceDictionary)?,
        })
    }
}

impl ReferenceDataSource for ReferenceMemorySource {
    fn query<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        interval: &SimpleInterval,
    ) -> HtsResult<ByteArrayIterator<'j>> {
        let startIndex = interval.getStart() - self.bases.getInterval().getStart();
        let stopIndex = startIndex.wrapping_add(interval.size());
        let array = env.new_local_ref(self.bases.getBases())?;
        ByteArrayIterator::range(env, array.into(), startIndex, stopIndex)
    }

    fn queryAndPrefetch<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<JObject<'j>> {
        let name = env.new_string(contig)?;
        let contigIndex = env
            .call_method(
                &self.sequenceDictionary,
                "getSequenceIndex",
                "(Ljava/lang/String;)I",
                &[(&name).into()],
            )?
            .i()?;
        let startIndex = start.wrapping_sub(i64::from(self.bases.getInterval().getStart())) as i32;
        let length = stop.wrapping_sub(start).wrapping_add(1) as i32;
        let basesBytes = self.bases.getBases();
        let size = env.get_array_length(basesBytes)?;
        let copy;
        let bytes: &JObject = if startIndex == 0 && length == size {
            basesBytes.as_ref()
        } else {
            validIndex(startIndex, size)?;
            let end = startIndex.wrapping_add(length);
            if end > size {
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: Asking for stop {stop} on contig {contig} but the ReferenceData only has data until {}.",self.bases.getInterval().getEnd())));
            }
            if length < 0 {
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: Asking for stop<start ({stop} < {start})")));
            }
            copy = env
                .call_static_method(
                    "java/util/Arrays",
                    "copyOfRange",
                    "([BII)[B",
                    &[basesBytes.into(), startIndex.into(), end.into()],
                )?
                .l()?;
            &copy
        };
        Ok(env.new_object(
            "htsjdk/samtools/reference/ReferenceSequence",
            "(Ljava/lang/String;I[B)V",
            &[(&name).into(), contigIndex.into(), bytes.into()],
        )?)
    }
    fn getSequenceDictionary<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Ok(env.new_local_ref(&self.sequenceDictionary)?)
    }
}
