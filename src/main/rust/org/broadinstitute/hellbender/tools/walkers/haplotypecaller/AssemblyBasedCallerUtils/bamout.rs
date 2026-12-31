//! HC BAM-out annotations. Each sample owns its reads. The evidence indices
//! refer to the original read list and retain the identity of filtered reads.
use crate::{
    allele_likelihoods_native::{bestAllelesBreakingTiesWithPriorities, SampleEvidenceLikelihoods},
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    likelihood_matrix::LikelihoodMatrix,
    queryname_sam::sam_error,
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};

pub const CALLABLE_REGION_TAG: &str = "CR";
pub const ALIGNMENT_REGION_TAG: &str = "AR";

pub fn haplotypeAlignmentTiebreakingPriority(h: &Haplotype) -> f64 {
    let referenceTerm = i32::from(h.isReference());
    let cigarTerm = h.getCigar().map_or(0, |c| 1 - c.len() as i32);
    f64::from(referenceTerm) + f64::from(cigarTerm)
}

fn setReadTag(read: &mut SAMRecord, name: &str, value: String) -> HtsResult<()> {
    read.setAttribute(name, SAMTagValue::String(value))
        .map_err(|e| sam_error(e.into()))?;
    Ok(())
}

fn checkReads(reads: &[SAMRecord], ids: &[usize]) -> HtsResult<i32> {
    if ids.iter().any(|&id| id >= reads.len()) {
        return Err(internal("Missing read for sample likelihood"));
    }
    i32::try_from(ids.len()).map_err(internal)
}

pub fn annotateReadLikelihoodsWithRegions(
    haplotypes: &[Haplotype],
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [&mut [SAMRecord]],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
) -> HtsResult<()> {
    annotateSelectedReadRegions(
        &haplotypes.iter().collect::<Vec<_>>(),
        samples,
        reads,
        isNaturalLog,
        callableRegion,
    )
}

pub(crate) fn annotateSelectedReadRegions(
    haplotypes: &[&Haplotype],
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [&mut [SAMRecord]],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
) -> HtsResult<()> {
    if reads.len() != samples.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    let priorities = haplotypes
        .iter()
        .copied()
        .map(haplotypeAlignmentTiebreakingPriority)
        .collect::<Vec<_>>();
    let mut bestHaplotypes = Vec::new();
    for (s, (sample, group)) in samples.iter().zip(reads.iter()).enumerate() {
        let width = checkReads(group, sample.evidence())?;
        let rows: Vec<_> = sample.rows().iter().map(Vec::as_slice).collect();
        let matrix = LikelihoodMatrix::new(&rows, width).map_err(internal)?;
        let best = bestAllelesBreakingTiesWithPriorities(matrix, &priorities, isNaturalLog)?;
        bestHaplotypes.extend(
            sample
                .evidence()
                .iter()
                .zip(best)
                .map(|(&id, b)| (s, id, b.allele)),
        );
    }
    // Keep the two AR passes and only assign CR after all AR writes succeed.
    for _ in 0..2 {
        for &(s, id, index) in &bestHaplotypes {
            let region = index
                .and_then(|i| haplotypes[i].getGenomeLocation())
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            setReadTag(&mut reads[s][id], ALIGNMENT_REGION_TAG, region.toString())?;
        }
    }
    let callable = callableRegion.toString();
    for (sample, group) in samples.iter().zip(reads.iter_mut()) {
        for &id in sample.evidence() {
            setReadTag(&mut group[id], CALLABLE_REGION_TAG, callable.clone())?;
        }
    }
    Ok(())
}

pub const SUPPORTED_ALLELES_TAG: &str = "XA";

pub(crate) fn appendSupportedAllele(read: &mut SAMRecord, allele: &str) -> HtsResult<()> {
    use crate::queryname_sam::unsupported;

    // SAMRecordToGATKReadAdapter.getAttributeAsString permits old numeric
    // values too. Preserve the comma and space even for an empty string.
    let mut value = match read
        .getAttribute(SUPPORTED_ALLELES_TAG)
        .map_err(|e| sam_error(e.into()))?
    {
        None => return setReadTag(read, SUPPORTED_ALLELES_TAG, allele.to_owned()),
        Some(SAMTagValue::String(text)) => {
            let mut v = String::with_capacity(text.len() + 2 + allele.len());
            v.push_str(text);
            v
        }
        Some(SAMTagValue::ByteArray(bytes)) => {
            String::from_utf8(bytes.toVec()).map_err(|_| unsupported("non-UTF-8 XA tag"))?
        }
        Some(SAMTagValue::Character(c)) => String::from_utf16_lossy(&[*c]),
        Some(SAMTagValue::Float(x)) => rupicard_jdk::java::lang::double::floatToString(*x),
        Some(v) => v
            .asInteger()
            .ok_or_else(|| unsupported("non-byte array XA tag"))?
            .to_string(),
    };
    value.push_str(", ");
    value.push_str(allele);
    setReadTag(read, SUPPORTED_ALLELES_TAG, value)
}

/// HC calls this with the untrimmed call and the post-annotation evidence.
/// Each evidence item is a single GATKRead; preserve repeated indices and
/// visit them in matrix column order. Filtered-out reads are never updated.
pub fn annotateReadLikelihoodsWithSupportedAlleles(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    alleles: &[ruhtsjdk::htsjdk::variant::variantcontext::Allele],
    samples: &[crate::allele_likelihoods_native::MarginalizedReads<'_>],
    reads: &mut [&mut [SAMRecord]],
    isNaturalLog: bool,
) -> HtsResult<()> {
    use crate::{
        allele_likelihoods_native::bestAllelesBreakingTies,
        depth_per_allele_by_sample_native::AlleleDepths, queryname_sam::exception,
    };

    if reads.len() != samples.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    // Both Java paths collect the same unique VC alleles into a HashMap
    // and marginalize to singleton rows. Matrix order can differ from VC order.
    let selection = AlleleDepths::new(vc, alleles, isNaturalLog);
    let Some(rows) = selection.subsetRows()? else {
        let missing = vc
            .getAlleles()
            .iter()
            .find(|a| !alleles.contains(a))
            .ok_or_else(|| internal("Inconsistent allele selection"))?;
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!(
                "missing old allele {} in likelihood collection ",
                missing.toString()
            ),
        ));
    };
    let mut informative = Vec::new();
    for (s, (sample, group)) in samples.iter().zip(reads.iter()).enumerate() {
        let width = checkReads(group, sample.evidence())?;
        if sample.rows().len() != alleles.len() || sample.isNaturalLog != isNaturalLog {
            return Err(internal(
                "Inconsistent sample allele dimensions or likelihood scale",
            ));
        }
        let borrowed = rows
            .order
            .iter()
            .map(|&(a, _)| sample.rows()[a].as_slice())
            .collect::<Vec<_>>();
        let matrix = LikelihoodMatrix::new(&borrowed, width).map_err(internal)?;
        let best = bestAllelesBreakingTies(matrix, rows.reference, isNaturalLog);
        for (&id, b) in sample.evidence().iter().zip(best) {
            if b.isInformative() {
                let row = b
                    .allele
                    .ok_or_else(|| internal("Missing informative allele"))?;
                informative.push((s, id, rows.order[row].1));
            }
        }
    }
    let mut labels = vec![None; rows.order.len()];
    for (s, id, slot) in informative {
        let label = labels[slot]
            .get_or_insert_with(|| format!("{}:{}={}", vc.getContig(), vc.getStart(), slot));
        appendSupportedAllele(&mut reads[s][id], label)?;
    }
    Ok(())
}
