//! PathSeq reference k-mer generation, native serialization and membership input.
#![allow(non_snake_case)]
use crate::{
    bucket_utils_native as bucket,
    failure::{Failure, HtsResult},
    large_long_hopscotch_set::LargeLongHopscotchSet,
    long_bloom_filter::LongBloomFilter,
    long_hopscotch_set::{ioFailure, readInt},
    ps_kmer_bloom_filter::PSKmerBloomFilter,
    ps_kmer_collection::{canonicalizeAndMask, PSKmerCollection},
    ps_kmer_set::PSKmerSet,
    reference_file_spark_source::ReferenceFileSparkSource,
    sv_kmer_short::SVKmerShort,
    sv_kmerizer::SVKmerizer,
};
use std::io::{BufReader, BufWriter, Read, Write};

pub const HOPSCOTCH_SET_EXTENSION: &str = ".hss";
pub const BLOOM_FILTER_EXTENSION: &str = ".bfi";

pub fn getMaskedKmersFromLocalReference(
    reference: &ReferenceFileSparkSource<'_>,
    kSize: i32,
    kSpace: i32,
    mask: SVKmerShort,
) -> HtsResult<Vec<Vec<i64>>> {
    let records = reference.getAllReferenceBases()?;
    let seed = SVKmerShort::new(kSize)
        .map_err(|message| Failure(3, format!("java.lang.IllegalArgumentException: {message}")))?;
    records
        .iter()
        .map(|(_, record)| {
            SVKmerizer::stream(record.getBases(), kSize, kSpace, seed)
                .map(|kmer| canonicalizeAndMask(kmer, kSize, mask))
                .collect()
        })
        .collect()
}
pub fn longArrayCollectionSize(lists: &[Vec<i64>]) -> i64 {
    lists
        .iter()
        .fold(0_i64, |size, values| size.wrapping_add(values.len() as i64))
}
pub fn longArrayCollectionToSet(
    longs: &[Vec<i64>],
    numLongs: i64,
) -> HtsResult<LargeLongHopscotchSet> {
    let mut set = LargeLongHopscotchSet::new(numLongs)?;
    for values in longs {
        set.addAll(values)?;
    }
    Ok(set)
}
pub fn longArrayCollectionToBloomFilter(
    longs: &[Vec<i64>],
    numLongs: i64,
    fpp: f64,
) -> HtsResult<LongBloomFilter> {
    let mut set = LongBloomFilter::new(numLongs, fpp)?;
    for values in longs {
        set.addAll(values);
    }
    Ok(set)
}

pub(crate) fn writeHeader(output: &mut impl Write, k: i32, mask: SVKmerShort) -> HtsResult<()> {
    output.write_all(&[1]).map_err(ioFailure)?;
    output.write_all(&k.to_be_bytes()).map_err(ioFailure)?;
    output.write_all(&mask.serialize()).map_err(ioFailure)?;
    output.write_all(&[1]).map_err(ioFailure)
}
pub(crate) fn readHeader(input: &mut impl Read) -> HtsResult<(i32, SVKmerShort)> {
    fn marker(input: &mut impl Read) -> HtsResult<()> {
        let mut byte = [0];
        input.read_exact(&mut byte).map_err(ioFailure)?;
        if byte != [1] {
            return Err(Failure(
                3,
                "com.esotericsoftware.kryo.KryoException: Invalid PathSeq object reference.".into(),
            ));
        }
        Ok(())
    }
    marker(input)?;
    let k = readInt(input)?;
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes).map_err(ioFailure)?;
    marker(input)?;
    Ok((k, SVKmerShort::deserialize(bytes)))
}

fn outputName(uri: &str, extension: &str) -> String {
    if uri.to_lowercase().ends_with(extension) {
        uri.to_owned()
    } else {
        format!("{uri}{extension}")
    }
}
fn writeObject(
    uri: &str,
    serialize: impl FnOnce(&mut BufWriter<std::fs::File>) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut output = BufWriter::new(bucket::createFile(uri)?);
    serialize(&mut output)?;
    output.flush().map_err(ioFailure)?;
    let output = output
        .into_inner()
        .map_err(|error| ioFailure(error.into_error()))?;
    #[cfg(unix)]
    bucket::closeFile(output).map_err(ioFailure)?;
    Ok(())
}
pub fn writeKmerSet(uri: &str, set: &PSKmerSet) -> HtsResult<()> {
    writeObject(&outputName(uri, HOPSCOTCH_SET_EXTENSION), |out| {
        set.serialize(out)
    })
}
pub fn writeKmerBloomFilter(uri: &str, set: &PSKmerBloomFilter) -> HtsResult<()> {
    writeObject(&outputName(uri, BLOOM_FILTER_EXTENSION), |out| {
        set.serialize(out)
    })
}
pub fn readKmerFilter(uri: &str) -> HtsResult<Box<dyn PSKmerCollection>> {
    readKmerFilterWithLimit(uri, usize::MAX)
}
/// Callers may impose a limit in hash slots or Bloom bucket bytes before allocation.
pub fn readKmerFilterWithLimit(
    uri: &str,
    maxCapacity: usize,
) -> HtsResult<Box<dyn PSKmerCollection>> {
    let mut input = BufReader::new(bucket::openFile(uri)?);
    if uri.ends_with(HOPSCOTCH_SET_EXTENSION) {
        Ok(Box::new(PSKmerSet::deserialize(&mut input, maxCapacity)?))
    } else if uri.ends_with(BLOOM_FILTER_EXTENSION) {
        Ok(Box::new(PSKmerBloomFilter::deserialize(
            &mut input,
            maxCapacity,
        )?))
    } else {
        Err(crate::user_exception::UserException::BadInput(format!(
            "Unknown kmer set extension in file name {uri}"
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ps_utils::parseMask, sv_kmer::SVKmer};
    use rupicard_jdk::java::lang::j_str::JStr;

    #[test]
    fn ps_kmer_canonicalization_precedes_asymmetric_mask() {
        let raw = SVKmerizer::toKmer(b"GTA", SVKmerShort::new(3).unwrap()).unwrap();
        let mask = SVKmerShort::getMask(&[0], 3);
        // GTA reverse-complements to TAC; masking the leftmost base yields AAC.
        assert_eq!(canonicalizeAndMask(raw, 3, mask).unwrap(), 1);
        assert_ne!(
            canonicalizeAndMask(raw, 3, mask).unwrap(),
            raw.mask(mask).canonical(3).unwrap().getLong()
        );
    }
    #[test]
    fn ps_kmer_mask_parsing_and_suffix_contract() {
        assert_eq!(parseMask(Some(&JStr::from("0,2,,")), 3).unwrap(), [0, 2]);
        assert!(parseMask(Some(&JStr::from("0,,2")), 3).is_err());
        assert!(parseMask(Some(&JStr::from("3")), 3).is_err());
        assert_eq!(outputName("host.HSS", ".hss"), "host.HSS");
        assert_eq!(outputName("host", ".bfi"), "host.bfi");
    }
    #[test]
    fn ps_kmer_hash_roundtrip_preserves_membership_and_layout() {
        let data = vec![vec![0, 1, 1, 16, 21]];
        let set = PSKmerSet::new(
            longArrayCollectionToSet(&data, 5).unwrap(),
            3,
            SVKmerShort::fromLong(-1),
        );
        let mut bytes = Vec::new();
        set.serialize(&mut bytes).unwrap();
        assert_eq!(
            &bytes[..14],
            &[1, 0, 0, 0, 3, 255, 255, 255, 255, 255, 255, 255, 255, 1]
        );
        let restored = PSKmerSet::deserialize(&mut bytes.as_slice(), 10000).unwrap();
        assert!(set.equals(&restored));
        assert_eq!(restored.getKmerSet().size(), 4);
        for raw in 0..64 {
            let raw = SVKmerShort::fromLong(raw);
            let expected = [0, 1, 16, 21]
                .contains(&canonicalizeAndMask(raw, 3, SVKmerShort::fromLong(-1)).unwrap());
            assert_eq!(restored.contains(raw).unwrap(), expected);
        }
        let mut replay = Vec::new();
        restored.serialize(&mut replay).unwrap();
        assert_eq!(bytes, replay);
    }
    #[test]
    fn ps_kmer_bloom_duplicate_count_and_serialized_fpp() {
        let data = vec![vec![1; 80], vec![16; 20]];
        let count = longArrayCollectionSize(&data);
        assert_eq!(count, 100);
        let set = PSKmerBloomFilter::new(
            longArrayCollectionToBloomFilter(&data, count, 0.001).unwrap(),
            3,
            SVKmerShort::fromLong(-1),
            count,
        );
        let mut bytes = Vec::new();
        set.serialize(&mut bytes).unwrap();
        assert_eq!(
            &bytes[bytes.len() - 8..],
            &set.getFalsePositiveProbability().to_be_bytes()
        );
        let restored = PSKmerBloomFilter::deserialize(&mut bytes.as_slice(), 10000).unwrap();
        assert!(restored.equals(&set));
        assert_eq!(
            restored.getFalsePositiveProbability().to_bits(),
            set.getFalsePositiveProbability().to_bits()
        );
        assert!(restored.contains(SVKmerShort::fromLong(1)).unwrap());
        assert!(restored.contains(SVKmerShort::fromLong(16)).unwrap());
        let mut replay = Vec::new();
        restored.serialize(&mut replay).unwrap();
        assert_eq!(bytes, replay);
    }
}
