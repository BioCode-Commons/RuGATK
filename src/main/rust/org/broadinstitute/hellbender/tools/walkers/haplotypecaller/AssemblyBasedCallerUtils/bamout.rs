//! HC BAM-out annotations. Each sample owns its reads. The evidence indices
//! refer to the original read list and retain the identity of filtered reads.
use crate::{
    allele_likelihoods_native::{
        bestAllelesBreakingTiesWithPriorities, EvidenceAliases, MarginalizedReads,
        SampleEvidenceLikelihoods,
    },
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    likelihood_matrix::LikelihoodMatrix,
    queryname_sam::sam_error,
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMRecord, SAMTagValue},
    variant::variantcontext::{Allele, VariantContext},
};
use std::borrow::Cow;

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

trait BamReadGroup {
    fn count(&self) -> usize;
    fn readMut(&mut self, id: usize) -> Option<&mut SAMRecord>;
}

impl BamReadGroup for &mut [SAMRecord] {
    fn count(&self) -> usize {
        self.len()
    }
    fn readMut(&mut self, id: usize) -> Option<&mut SAMRecord> {
        self.get_mut(id)
    }
}

impl BamReadGroup for Vec<Cow<'_, SAMRecord>> {
    fn count(&self) -> usize {
        self.len()
    }
    fn readMut(&mut self, id: usize) -> Option<&mut SAMRecord> {
        self.get_mut(id).map(Cow::to_mut)
    }
}

fn checkReads(count: usize, ids: &[usize]) -> HtsResult<i32> {
    if ids.iter().any(|&id| id >= count) {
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
    annotateRegions(haplotypes, samples, reads, isNaturalLog, callableRegion)
}

/// Realignment already owns changed reads. Detach a borrowed read only
/// on its first tag write. Neither rejected reads nor neighbors sharing
/// the same source record should be modified by this assembly.
pub fn annotateReadLikelihoodsWithRegionsCow(
    haplotypes: &[Haplotype],
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [Vec<Cow<'_, SAMRecord>>],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
) -> HtsResult<()> {
    annotateRegions(haplotypes, samples, reads, isNaturalLog, callableRegion)
}

/// The final AR assignment on Java's shared object is the last occurrence
/// in the original evidence order. CR is the same for the entire region.
pub(crate) fn annotateReadLikelihoodsWithRegionsCowWithAliases(
    haplotypes: &[Haplotype],
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [Vec<Cow<'_, SAMRecord>>],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
    aliases: &EvidenceAliases,
) -> HtsResult<()> {
    annotateReadLikelihoodsWithRegionsCow(
        haplotypes, samples, reads, isNaturalLog, callableRegion,
    )?;
    syncTag(reads, aliases, ALIGNMENT_REGION_TAG)
}

/// Only AR and XA are written as strings. An untouched XA can have another
/// SAM type; leave its original value and array signedness intact.
fn syncTag(
    reads: &mut [Vec<Cow<'_, SAMRecord>>],
    aliases: &EvidenceAliases,
    name: &str,
) -> HtsResult<()> {
    for ((s, id), (source, owner)) in aliases.iter() {
        let Some(SAMTagValue::String(value)) = reads[source][owner]
            .getAttribute(name).map_err(|e| sam_error(e.into()))?
        else {
            continue;
        };
        if matches!(
            reads[s][id].getAttribute(name).map_err(|e| sam_error(e.into()))?,
            Some(SAMTagValue::String(old)) if old == value
        ) {
            continue;
        }
        let value = value.clone();
        setReadTag(reads[s][id].to_mut(), name, value)?;
    }
    Ok(())
}

fn annotateRegions<G: BamReadGroup>(
    haplotypes: &[Haplotype],
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [G],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
) -> HtsResult<()> {
    if reads.len() != samples.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    let priorities = haplotypes
        .iter()
        .map(haplotypeAlignmentTiebreakingPriority)
        .collect::<Vec<_>>();
    let mut bestHaplotypes = Vec::new();
    for (s, (sample, group)) in samples.iter().zip(reads.iter()).enumerate() {
        let width = checkReads(group.count(), sample.evidence())?;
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
    let mut labels = vec![None; haplotypes.len()];
    for _ in 0..2 {
        for &(s, id, index) in &bestHaplotypes {
            let index = index.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            if labels[index].is_none() {
                let region = haplotypes[index].getGenomeLocation()
                    .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                labels[index] = Some(region.toString());
            }
            let read = reads[s].readMut(id).expect("checked evidence index");
            let label = labels[index].as_ref().expect("assigned alignment label");
            setReadTag(read, ALIGNMENT_REGION_TAG, label.clone())?;
        }
    }
    let callable = callableRegion.toString();
    for (sample, group) in samples.iter().zip(reads.iter_mut()) {
        for &id in sample.evidence() {
            let read = group.readMut(id).expect("checked evidence index");
            setReadTag(read, CALLABLE_REGION_TAG, callable.clone())?;
        }
    }
    Ok(())
}

pub const SUPPORTED_ALLELES_TAG: &str = "XA";

fn appendSupportedAllele(read: &mut SAMRecord, allele: &str) -> HtsResult<()> {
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
    vc: &VariantContext,
    alleles: &[Allele],
    samples: &[MarginalizedReads<'_>],
    reads: &mut [&mut [SAMRecord]],
    isNaturalLog: bool,
) -> HtsResult<()> {
    let tags = supportedAlleles(vc, alleles, samples, reads, |group| group.len(), isNaturalLog)?;
    tags.applyToGroups(reads)
}

/// The untrimmed call is consumed by annotation. This result retains only
/// informative evidence IDs and the labels used by those reads, without
/// retaining a borrow of any read, likelihood matrix or VariantContext.
pub struct SupportedAlleleTags {
    informative: Vec<(usize, usize, usize)>,
    labels: Vec<Option<String>>,
}

impl SupportedAlleleTags {
    pub fn apply(self, reads: &mut [Vec<Cow<'_, SAMRecord>>]) -> HtsResult<()> {
        self.applyToGroups(reads)
    }

    pub(crate) fn applyWithAliases(
        mut self,
        reads: &mut [Vec<Cow<'_, SAMRecord>>],
        aliases: &EvidenceAliases,
    ) -> HtsResult<()> {
        if aliases.is_empty() || self.informative.is_empty() {
            return self.apply(reads);
        }
        // Marginalization can omit the owner itself. Redirect each append
        // in matrix order, then publish the complete string to every copy
        // before the next event tests SAMRecord equality or emits a read.
        for (s, id, _) in &mut self.informative {
            (*s, *id) = aliases.owner((*s, *id));
        }
        self.apply(reads)?;
        syncTag(reads, aliases, SUPPORTED_ALLELES_TAG)
    }

    fn applyToGroups<G: BamReadGroup>(self, reads: &mut [G]) -> HtsResult<()> {
        for (s, id, slot) in self.informative {
            let read = reads.get_mut(s).and_then(|group| group.readMut(id))
                .ok_or_else(|| internal("Missing read for sample likelihood"))?;
            let label = self.labels[slot].as_deref().expect("informative allele label");
            appendSupportedAllele(read, label)?;
        }
        Ok(())
    }
}

/// Keep this Result pending until the variant annotations have succeeded.
/// Only then apply it to the same read groups, before publishing haplotype
/// support or looking up the next event's evidence. In particular, the XA
/// tag is read at application time so duplicate read IDs always append.
pub fn prepareSupportedAlleles(
    vc: &VariantContext,
    alleles: &[Allele],
    samples: &[MarginalizedReads<'_>],
    reads: &[&[Cow<'_, SAMRecord>]],
    isNaturalLog: bool,
) -> HtsResult<SupportedAlleleTags> {
    supportedAlleles(vc, alleles, samples, reads, |group| group.len(), isNaturalLog)
}

fn supportedAlleles<G>(
    vc: &VariantContext,
    alleles: &[Allele],
    samples: &[MarginalizedReads<'_>],
    reads: &[G],
    widthOf: impl Fn(&G) -> usize,
    isNaturalLog: bool,
) -> HtsResult<SupportedAlleleTags> {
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
    let mut labels = vec![None; rows.order.len()];
    for (s, (sample, group)) in samples.iter().zip(reads.iter()).enumerate() {
        let width = checkReads(widthOf(group), sample.evidence())?;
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
                let slot = rows.order[row].1;
                labels[slot].get_or_insert_with(|| format!("{}:{}={}", vc.getContig(), vc.getStart(), slot));
                informative.push((s, id, slot));
            }
        }
    }
    Ok(SupportedAlleleTags { informative, labels })
}
