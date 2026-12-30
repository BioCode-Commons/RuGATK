use super::*;
use crate::{gatk_exception::GATKException, ps_utils::getMatchesLessDeletions,
    queryname_sam::exception, user_exception::UserException};
use ruhtsjdk::htsjdk::samtools::{Cigar, SAMRecord, SAMSequenceRecord, SAMTagValue, TextCigarCodec};
use rupicard_jdk::java::lang::{integer, j_str::JStr};

struct PSPathogenHitAlignment { numMatches: i32, accession: String }
fn split(text: &str, delimiter: char) -> Vec<&str> {
    let mut parts = text.split(delimiter).collect::<Vec<_>>();
    if !text.is_empty() { while parts.last() == Some(&"") { parts.pop(); } }
    parts
}
fn mismatchCount(value: &SAMTagValue) -> HtsResult<i32> {
    let n = match value {
        SAMTagValue::String(text) => integer::parseInt(&JStr::from(text.as_str())).ok(),
        SAMTagValue::Character(c) => integer::parseInt(&JStr::from_slice(&[*c])).ok(),
        other => other.asInteger().and_then(|v|i32::try_from(v).ok()),
    };
    n.ok_or_else(||GATKException::ReadAttributeTypeMismatch("NM","integer"))
}
fn getValidAlternateHits(read: &SAMRecord, tag: &str, cigarIndex: usize, mismatchIndex: usize,
    minimum: f64, warn: &mut impl FnMut(&str)) -> HtsResult<Vec<PSPathogenHitAlignment>> {
    let mut hits = Vec::new();
    let expected = mismatchIndex.max(cigarIndex)+1;
    if matches!(read.getAttribute(tag).map_err(|e|exception(e.className(),e))?,
        Some(SAMTagValue::ShortArray(_) | SAMTagValue::IntArray(_) | SAMTagValue::FloatArray(_))) {
        // These arrays use Object.toString, whose type@identity spelling has
        // neither delimiter. Its nondeterministic identity never enters the error.
        return Err(UserException::BadInput(format!("Error parsing {tag} tag: expected at least {expected} values per alignment but found 1")));
    }
    if let Some(value) = crate::read_utils_native::getAttributeAsString(read,tag)? {
        for token in split(&value,';') {
            let fields = split(token,',');
            if fields.len() < expected {
                return Err(UserException::BadInput(format!("Error parsing {tag} tag: expected at least {expected} values per alignment but found {}",fields.len())));
            }
            let mismatches = integer::parseInt(&JStr::from(fields[mismatchIndex]))
                .map_err(|e|Failure(3,e.to_string()))?;
            let cigar = TextCigarCodec::decode(fields[cigarIndex])
                .map_err(|e|exception("java.lang.IllegalArgumentException",e))?;
            let matches = getMatchesLessDeletions(Some(&cigar),mismatches,warn)?;
            if f64::from(matches) >= minimum {
                hits.push(PSPathogenHitAlignment { numMatches: matches,
                    accession: SAMSequenceRecord::truncateSequenceName(fields[0]).to_owned() });
            }
        }
    }
    Ok(hits)
}
pub fn getValidHits(read: &SAMRecord, database: &PSTaxonomyDatabase, minIdentity: f64,
    identityMargin: f64, warn: &mut impl FnMut(&str)) -> HtsResult<Vec<i32>> {
    if !crate::read_walker_native::mapped(read) { return Ok(Vec::new()); }
    let value = read.getAttribute("NM").map_err(|e|exception(e.className(),e))?
        .ok_or_else(||UserException::BadInput("SAM flag indicates a read is mapped, but the NM tag is absent"))?;
    let length = read.tryGetReadBases().map_err(|e|exception(e.className(),e))?.map_or(0,|b|b.len() as i32);
    let minimum = minIdentity * f64::from(length);
    let mismatches = mismatchCount(value)?;
    let empty = Cigar::new();
    let cigar = read.getCigarOrNull().map_err(|e|exception(e.className(),e))?.unwrap_or(&empty);
    let matches = getMatchesLessDeletions(Some(cigar),mismatches,warn)?;
    let mut hits = Vec::new();
    if f64::from(matches) >= minimum {
        hits.push(PSPathogenHitAlignment { numMatches:matches,
            accession:SAMSequenceRecord::truncateSequenceName(read.getReferenceName()).to_owned() });
    }
    hits.extend(getValidAlternateHits(read,"XA",2,3,minimum,warn)?);
    hits.extend(getValidAlternateHits(read,"SA",3,5,minimum,warn)?);
    let Some(best) = hits.iter().map(|hit|hit.numMatches).max() else { return Ok(Vec::new()) };
    let minimum = (1.0-identityMargin)*f64::from(best);
    let mut ids = IdSet::new();
    for hit in hits {
        if f64::from(hit.numMatches) >= minimum {
            if let Some(id)=database.taxIdFor(&hit.accession) { ids.put(id,()); }
        }
    }
    Ok(ids.keySet().copied().collect())
}
pub fn mapGroupedReadsToTax(reads: &mut [SAMRecord], database: &PSTaxonomyDatabase,
    minIdentity: f64, identityMargin: f64, warn: &mut impl FnMut(&str)) -> HtsResult<PSPathogenAlignmentHit> {
    let mates = reads.len() as i32;
    let mut ids = Vec::new();
    for read in reads.iter() { ids.extend(getValidHits(read,database,minIdentity,identityMargin,warn)?); }
    let taxIDs = if mates > 1 {
        let mut counts = ComparableHashMap::new();
        for id in ids { let count=counts.get(&id).copied().unwrap_or(0i64); counts.put(id,count.wrapping_add(1)); }
        counts.entrySet().filter_map(|(&id,&count)|(count==i64::from(mates)).then_some(id)).collect::<Vec<_>>()
    } else { ids };
    if !taxIDs.is_empty() {
        let tag=taxIDs.iter().map(i32::to_string).collect::<Vec<_>>().join(",");
        for read in reads {
            read.setAttribute(HITS_TAG,Some(SAMTagValue::String(tag.clone())))
                .map_err(|e|exception(e.className(),e))?;
        }
    }
    Ok(PSPathogenAlignmentHit::new(taxIDs,mates))
}
pub fn groupPairedReadsPartition(reads: impl IntoIterator<Item=HtsResult<SAMRecord>>,
    readsPerPartitionGuess: i32) -> HtsResult<Vec<Vec<SAMRecord>>> {
    let capacity=readsPerPartitionGuess/2;
    if capacity<0 { return Err(exception("java.lang.IllegalArgumentException",format!("Illegal Capacity: {capacity}"))); }
    let mut result=Vec::new();let mut reads=reads.into_iter();
    while let Some(first)=reads.next() {
        let first=first?;let second=reads.next().transpose()?;
        if second.as_ref().is_none_or(|read|read.getReadName()!=first.getReadName()) {
            return Err(UserException::BadInput(format!("Found an unpaired read but expected all reads to be paired: {}",first.getReadName().unwrap_or("null"))));
        }
        if first.getReadName().is_none() { return Err(exception("java.lang.NullPointerException","Cannot invoke String.equals because read name is null")); }
        result.push(vec![first,second.expect("checked mate")]);
    }
    Ok(result)
}
