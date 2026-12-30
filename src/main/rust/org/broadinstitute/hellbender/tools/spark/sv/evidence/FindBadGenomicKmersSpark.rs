//! Reference-wide DUST-filtered k-mer counts and high-copy FASTA union.
#![allow(non_snake_case)]
use crate::{
    bucket_utils_native,
    failure::{Failure, HtsResult},
    hopscotch_collection::HopscotchEntry,
    hopscotch_map_spark::HopscotchMapSpark,
    reference_spark_source::ReferenceSparkSource,
    sv_dust_filtered_kmerizer::SVDUSTFilteredKmerizer,
    sv_kmer::SVKmer,
    sv_kmer_long::SVKmerLong,
    sv_reference_utils::{getReferenceBasesRDD, ReferenceBasesRDD},
};
use ruhtsjdk::htsjdk::samtools::{util::BufferedLineReader, SAMSequenceDictionary};
use std::cell::Cell;
pub const REF_RECORD_LEN: i32 = 10000;
pub const REF_RECORDS_PER_PARTITION: i32 = 1024 * 1024 / REF_RECORD_LEN;
pub const MAX_KMER_FREQ: i32 = 3;

// Mutate counts without changing immutable keys or ordered bucket chains.
struct CountEntry {
    key: SVKmerLong,
    count: Cell<i32>,
}
impl HopscotchEntry for CountEntry {
    type Key = SVKmerLong;
    fn toKey(&self) -> &SVKmerLong {
        &self.key
    }
    fn keyHash(key: &SVKmerLong) -> i32 {
        key.hashCode()
    }
}
fn argument(ok: bool, message: &str) -> HtsResult<()> {
    if ok {
        Ok(())
    } else {
        Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: {message}"),
        ))
    }
}
fn dustConstructorFailure(kSize: i32, message: String) -> Failure {
    // Only this explicit constructor guard is a GATKException upstream.
    // Canonicalization and other constructor failures retain their own class.
    let class = if kSize < 4 {
        "org.broadinstitute.hellbender.exceptions.GATKException"
    } else {
        "java.lang.IllegalArgumentException"
    };
    Failure(3, format!("{class}: {message}"))
}
fn addCount(map: &mut HopscotchMapSpark<CountEntry>, key: SVKmerLong, count: i32) -> HtsResult<()> {
    if let Some(entry) = map.find(&key) {
        entry.count.set(entry.count.get().wrapping_add(count));
    } else {
        argument(count >= 0, "initializing count is negative")?;
        map.add(CountEntry {
            key,
            count: Cell::new(count),
        })?;
    }
    Ok(())
}
pub fn collectUbiquitousKmersInReference(
    kSize: i32,
    maxDUSTScore: i32,
    maxKmerFreq: i32,
    reference: &ReferenceBasesRDD,
) -> HtsResult<Vec<SVKmerLong>> {
    collectWithSerializer(kSize, maxDUSTScore, maxKmerFreq, reference, false)
}
fn collectWithSerializer(
    kSize: i32,
    maxDUSTScore: i32,
    maxKmerFreq: i32,
    reference: &ReferenceBasesRDD,
    javaSerializer: bool,
) -> HtsResult<Vec<SVKmerLong>> {
    argument(kSize > 0, "provided kmer size is non positive")?;
    argument(
        maxDUSTScore > 0,
        "provided DUST filter score is non positive",
    )?;
    argument(maxKmerFreq > 0, "provided kmer frequency is non positive")?;
    argument(
        reference.partitions > 0,
        "Number of partitions must be positive.",
    )?;
    let hashSize = 2 * REF_RECORDS_PER_PARTITION;
    let mut reducers: Vec<_> = (0..reference.partitions)
        .map(|_| HopscotchMapSpark::new(hashSize))
        .collect();
    for partition in 0..reference.partitions {
        let mut counts = HopscotchMapSpark::new(hashSize);
        for sequence in reference.partition(partition) {
            let kmers = SVDUSTFilteredKmerizer::canonicalStream(
                sequence,
                kSize,
                maxDUSTScore,
                SVKmerLong::default(),
            )
            .map_err(|e| dustConstructorFailure(kSize, e))?;
            for kmer in kmers {
                let kmer = kmer
                    .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
                addCount(&mut counts, kmer, 1)?;
            }
        }
        // The original JavaSerializer reaches these mapper keys before
        // the reducer's frequency filter. SVKmerLong is not Serializable;
        // no bytes are serialized and an empty mapper has no such failure.
        if javaSerializer && counts.iterator().next().is_some() {
            return Err(Failure(3,
                "org.apache.spark.SparkException: Job aborted due to stage failure: not serializable result: org.broadinstitute.hellbender.tools.spark.sv.utils.SVKmerLong\nCaused by: java.io.NotSerializableException: org.broadinstitute.hellbender.tools.spark.sv.utils.SVKmerLong".into()));
        }
        for entry in counts.iterator() {
            let bucket =
                i64::from(entry.key.hashCode()).rem_euclid(reference.partitions as i64) as usize;
            addCount(&mut reducers[bucket], entry.key, entry.count.get())?;
        }
    }
    Ok(reducers
        .iter()
        .flat_map(|table| table.iterator())
        .filter(|entry| entry.count.get() > maxKmerFreq)
        .map(|entry| entry.key)
        .collect())
}
pub fn findBadGenomicKmers(
    kSize: i32,
    maxDUSTScore: i32,
    reference: &impl ReferenceSparkSource,
    readsDictionary: Option<&SAMSequenceDictionary>,
) -> HtsResult<Vec<SVKmerLong>> {
    findBadGenomicKmersWithSerializer(kSize, maxDUSTScore, reference, readsDictionary, false)
}
pub(crate) fn findBadGenomicKmersWithSerializer(
    kSize: i32,
    maxDUSTScore: i32,
    reference: &impl ReferenceSparkSource,
    readsDictionary: Option<&SAMSequenceDictionary>,
    javaSerializer: bool,
) -> HtsResult<Vec<SVKmerLong>> {
    let dictionary=reference.getReferenceSequenceDictionary(readsDictionary)?.ok_or_else(||Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: No reference dictionary available".into()))?;
    let chunks = getReferenceBasesRDD(
        kSize,
        reference,
        &dictionary,
        REF_RECORD_LEN,
        REF_RECORDS_PER_PARTITION,
    )?;
    collectWithSerializer(kSize, maxDUSTScore, MAX_KMER_FREQ, &chunks, javaSerializer)
}
pub fn processFasta(kSize: i32, maxDUSTScore: i32, filename: &str) -> HtsResult<Vec<SVKmerLong>> {
    let input = bucket_utils_native::openFile(filename)?;
    let size = bucket_utils_native::fileSize(filename)? as i32;
    if size < 0 {
        return Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: Illegal Capacity: {size}"),
        ));
    }
    let mut kmers = Vec::new();
    let mut reader = BufferedLineReader::new(input);
    let mut sequence = Vec::new();
    let append =
        |sequence: &mut Vec<u16>, result: &mut Vec<SVKmerLong>| -> HtsResult<()> {
            if !sequence.is_empty() {
                let values = SVDUSTFilteredKmerizer::canonicalStreamUtf16(
                    sequence,
                    kSize,
                    maxDUSTScore,
                    SVKmerLong::default(),
                )
                .map_err(|e| dustConstructorFailure(kSize, e))?;
                for value in values {
                    result.push(value.map_err(|e| {
                        Failure(3, format!("java.lang.IllegalArgumentException: {e}"))
                    })?);
                }
                sequence.clear();
            }
            Ok(())
        };
    while let Some(line)=reader.readLine().map_err(|e|Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Can't read high copy kmers fasta file {filename}: {e}")))? {
        if line.is_empty(){return Err(Failure(3,"java.lang.StringIndexOutOfBoundsException: String index out of range: 0".into()));}
        if line.starts_with('>'){append(&mut sequence,&mut kmers)?;}else{sequence.extend(line.encode_utf16());}
    }
    append(&mut sequence, &mut kmers)?;
    Ok(kmers)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn dust_constructor_preserves_upstream_exception_class() {
        let reference = ReferenceBasesRDD {
            records: vec![b"AACGT".to_vec()],
            partitions: 1,
        };
        let error = collectUbiquitousKmersInReference(3, 49, 3, &reference).unwrap_err();
        assert_eq!(error.0, 3);
        assert_eq!(error.1,"org.broadinstitute.hellbender.exceptions.GATKException: kmer size must be at least 4 for this filter to work properly.");
        let even = collectUbiquitousKmersInReference(4, 49, 3, &reference).unwrap_err();
        assert!(even.1.starts_with("java.lang.IllegalArgumentException:"));
    }
    #[test]
    fn java_serializer_fails_before_frequency_filter_but_not_on_empty_mapper() {
        let reference = ReferenceBasesRDD {
            records: vec![b"AACGT".to_vec()],
            partitions: 3,
        };
        assert!(collectWithSerializer(5, 49, 3, &reference, false)
            .unwrap()
            .is_empty());
        let error = collectWithSerializer(5, 49, 3, &reference, true).unwrap_err();
        assert!(error.1.starts_with("org.apache.spark.SparkException:"));
        assert!(error.1.ends_with("Caused by: java.io.NotSerializableException: org.broadinstitute.hellbender.tools.spark.sv.utils.SVKmerLong"));
        let empty = ReferenceBasesRDD {
            records: vec![b"NNNNN".to_vec()],
            partitions: 3,
        };
        assert!(collectWithSerializer(5, 49, 3, &empty, true)
            .unwrap()
            .is_empty());
        assert!(collectWithSerializer(3, 49, 3, &empty, true)
            .unwrap_err()
            .1
            .starts_with("org.broadinstitute.hellbender.exceptions.GATKException:"));
        assert_eq!(
            collectWithSerializer(5, 0, 3, &reference, true)
                .unwrap_err()
                .1,
            "java.lang.IllegalArgumentException: provided DUST filter score is non positive"
        );
    }
    #[test]
    fn threshold_is_strict_and_counts_across_partitions() {
        let reference = ReferenceBasesRDD {
            records: vec![b"AACGT".to_vec(); 4],
            partitions: 3,
        };
        let result = collectUbiquitousKmersInReference(5, 49, 3, &reference).unwrap();
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].toString(5), "AACGT");
        assert!(collectUbiquitousKmersInReference(5, 49, 4, &reference)
            .unwrap()
            .is_empty());
    }
    #[test]
    fn dust_and_ambiguity_are_applied_before_counting() {
        let reference = ReferenceBasesRDD {
            records: vec![b"AAAAAAAAAANNNNN".to_vec(); 5],
            partitions: 2,
        };
        assert!(collectUbiquitousKmersInReference(5, 1, 3, &reference)
            .unwrap()
            .is_empty());
        assert_eq!(
            collectUbiquitousKmersInReference(5, 3, 3, &reference)
                .unwrap()
                .len(),
            1
        );
    }
}
