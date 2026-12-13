//! CountBasesInReference uses the ReferenceWalker default single-locus window.
use crate::{
    base_utils::convertIUPACtoN,
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::createSetFromSequenceDictionary,
    interval_argument_collection::IntervalArgumentCollection,
    reference_file_source::with_reference,
    reference_types::{dictionary, text, Failure, HtsResult},
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

/// CachingIndexedFastaSequenceFile.getSubsequenceAt(String,long,long), for successive single-locus requests.
pub(crate) struct Cache {
    contig: i32,
    start: i64,
    stop: i64,
    bases: Vec<u8>,
}

impl Cache {
    pub(crate) fn new() -> Self {
        Self {
            contig: -1,
            start: 0,
            stop: -1,
            bases: Vec::new(),
        }
    }

    // CachingIndexedFastaSequenceFile.getSubsequenceAt, returning the requested slice.
    pub(crate) fn subsequence(
        &mut self,
        env: &mut JNIEnv,
        reference: &JObject,
        dict: &JObject,
        name: &str,
        start: i32,
        stop: i32,
    ) -> HtsResult<Vec<u8>> {
        let contig = env.new_string(name)?;
        if i64::from(stop) - i64::from(start) + 1 > 1_000_000 {
            let sequence = env
                .call_method(
                    reference,
                    "getSubsequenceAt",
                    "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                    &[
                        (&contig).into(),
                        i64::from(start).into(),
                        i64::from(stop).into(),
                    ],
                )?
                .l()?;
            let arr = JByteArray::from(env.call_method(sequence, "getBases", "()[B", &[])?.l()?);
            let mut bases = env.convert_byte_array(arr)?;
            bases.make_ascii_uppercase();
            convertIUPACtoN(&mut bases, true, start < 1).map_err(|e| Failure(2, e))?;
            return Ok(bases);
        }
        let record = env
            .call_method(
                dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&contig).into()],
            )?
            .l()?;
        if record.is_null() {
            let names = crate::reference_types::get_sequences(env, dict)?
                .into_iter()
                .map(|r| r.0)
                .collect::<Vec<_>>()
                .join(", ");
            return Err(Failure(
                2,
                format!("Contig {name} not present in the sequence dictionary [{names}]\n"),
            ));
        }
        let index = env
            .call_method(&record, "getSequenceIndex", "()I", &[])?
            .i()?;
        let length = env
            .call_method(&record, "getSequenceLength", "()I", &[])?
            .i()?;
        if stop > length {
            return Err(Failure(3,format!("htsjdk.samtools.SAMException: Query asks for data past end of contig. Query contig {name} start:{start} stop:{stop} contigLength:{length}")));
        }
        if self.contig != index || i64::from(start) < self.start || i64::from(stop) > self.stop {
            self.load(
                env,
                reference,
                name,
                i64::from(start),
                GenomeLoc {
                    index,
                    length,
                    start,
                    stop,
                },
            )?;
        }
        let first = (i64::from(start) - self.start) as usize;
        let last = (i64::from(stop) - self.start + 1) as usize;
        Ok(self.bases[first..last].to_vec())
    }
    fn load(
        &mut self,
        env: &mut JNIEnv,
        reference: &JObject,
        name: &str,
        locus: i64,
        interval: GenomeLoc,
    ) -> HtsResult<()> {
        const CACHE_SIZE: i64 = 1_000_000;
        const MISS_BACKUP: i64 = CACHE_SIZE / 1000;
        self.start = (locus - MISS_BACKUP).max(0);
        self.stop = (locus + CACHE_SIZE + MISS_BACKUP).min(i64::from(interval.length));
        self.contig = interval.index;
        self.bases = env.with_local_frame(8, |env| -> HtsResult<_> {
            let name = env.new_string(name)?;
            let sequence = env
                .call_method(
                    reference,
                    "getSubsequenceAt",
                    "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                    &[(&name).into(), self.start.into(), self.stop.into()],
                )?
                .l()?;
            let bytes = JByteArray::from(env.call_method(sequence, "getBases", "()[B", &[])?.l()?);
            Ok(env.convert_byte_array(bytes)?)
        })?;
        self.bases.make_ascii_uppercase();
        convertIUPACtoN(&mut self.bases, true, self.start == 0).map_err(|e| Failure(2, e))?;
        Ok(())
    }
}

pub(crate) fn traverse(
    env: &mut JNIEnv,
    raw: &str,
    options: &IntervalArgumentCollection,
    mut apply: impl FnMut(&[u8]) -> HtsResult<()>,
) -> HtsResult<()> {
    with_reference(env, raw, |env, reader| {
        let dict = dictionary(env, reader)?;
        let all;
        let intervals = if options.intervalsSpecified() {
            &options.getTraversalParameters(env, &dict)?.0
        } else {
            all = createSetFromSequenceDictionary(env, &dict)?;
            &all
        };
        let mut cache = Cache::new();
        for &interval in intervals {
            let name = env.with_local_frame(6, |env| -> HtsResult<_> {
                let rec = env
                    .call_method(
                        &dict,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[interval.index.into()],
                    )?
                    .l()?;
                text(env, &rec, "getSequenceName")
            })?;
            let mut locus = i64::from(interval.start);
            while locus <= i64::from(interval.stop) {
                if cache.contig != interval.index || locus < cache.start || locus > cache.stop {
                    cache.load(env, reader, &name, locus, interval)?;
                }
                let stop = cache.stop.min(i64::from(interval.stop));
                let start_index = (locus - cache.start) as usize;
                let end_index = (stop - cache.start + 1) as usize;
                let span = cache
                    .bases
                    .get(start_index..end_index)
                    .ok_or_else(|| Failure(3, "Truncated HTSJDK reference cache".into()))?;
                apply(span)?;
                locus = stop + 1;
            }
        }
        Ok(())
    })
}
