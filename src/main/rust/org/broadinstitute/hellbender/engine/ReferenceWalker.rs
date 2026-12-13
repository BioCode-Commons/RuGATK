//! CountBasesInReference uses the ReferenceWalker default single-locus window.
use crate::{
    base_utils::convertIUPACtoN,
    cached_reference::checkFastaPath,
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::createSetFromSequenceDictionary,
    interval_argument_collection::IntervalArgumentCollection,
    reference_types::{dictionary, hts_path, nio, pending, text, Failure, HtsResult},
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

/// CachingIndexedFastaSequenceFile.getSubsequenceAt(String,long,long), for successive single-locus requests.
struct Cache {
    contig: i32,
    start: i64,
    stop: i64,
    bases: Vec<u8>,
}

impl Cache {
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
    let hts = hts_path(env, raw)?;
    let path = nio(env, &hts)?;
    if let Some(reason) = checkFastaPath(env, &path)? {
        return Err(Failure(2, reason));
    }
    let reader = env
        .call_static_method(
            "htsjdk/samtools/reference/ReferenceSequenceFileFactory",
            "getReferenceSequenceFile",
            "(Ljava/nio/file/Path;ZZ)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
            &[(&path).into(), true.into(), true.into()],
        )?
        .l()?;
    let result = (|| {
        if !env.call_method(&reader, "isIndexed", "()Z", &[])?.z()? {
            return Err(Failure(3, "Expected indexed FASTA".into()));
        }
        let dict = dictionary(env, &reader)?;
        let all;
        let intervals = if options.intervalsSpecified() {
            &options.getTraversalParameters(env, &dict)?.0
        } else {
            all = createSetFromSequenceDictionary(env, &dict)?;
            &all
        };
        let mut cache = Cache {
            contig: -1,
            start: 0,
            stop: -1,
            bases: Vec::new(),
        };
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
                    cache.load(env, &reader, &name, locus, interval)?;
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
    })()
    .map_err(|e| pending(env, e));
    let closed = env
        .call_method(&reader, "close", "()V", &[])
        .map(|_| ())
        .map_err(|e| pending(env, e.into()));
    result.and(closed)
}
