//! Mutect2 fragment grouping, applied independently to each sample matrix.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    fragment::Fragment,
    likelihood_matrix::LikelihoodMatrix,
    queryname_sam::{exception, sam_error},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_map::HashMap as JavaMap,
};
use std::collections::HashMap;

#[path = "sample.rs"]
mod sample;
pub use sample::SampleEvidenceLikelihoods;

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "realign.rs"]
mod realign;
#[cfg(not(feature = "htsjdk-jni"))]
pub use realign::{changeEvidence, switchToNaturalLog};
#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) use realign::{changeEvidenceRecords, changeEvidenceRecordsWithAliases, EvidenceAliases};

pub struct GroupedEvidence<'a> {
    pub fragments: Vec<Fragment<'a>>,
    pub likelihoods: Vec<Vec<f64>>,
    pub isNaturalLog: bool,
}

/// A Java SAMRecord key, with the potentially fallible equality comparison
/// already resolved before entering the JDK map. The hash alone is not unique.
#[derive(Clone, Copy)]
struct ReadKey {
    hash: i32,
    first: usize,
}
impl JavaEq for ReadKey {
    fn java_equals(&self, other: &Self) -> bool {
        self.first == other.first
    }
}
impl JavaHash for ReadKey {
    fn java_hash(&self) -> i32 {
        self.hash
    }
}

fn identify<R: std::borrow::Borrow<SAMRecord>>(reads: &[R]) -> HtsResult<(Vec<ReadKey>, Vec<usize>)> {
    identifyAt(reads.len(), |i| Ok(reads[i].borrow()))
}

// Reuse the same equality and latest-index rules for the subset of
// sample evidence that overlaps one event. Never hash excluded records.
fn identifyAt<'r>(
    len: usize,
    readAt: impl Fn(usize) -> HtsResult<&'r SAMRecord>,
) -> HtsResult<(Vec<ReadKey>, Vec<usize>)> {
    let mut latest = Vec::with_capacity(len);
    // These buckets are used for lookups only. Group iteration below uses
    // Java HashMap.computeIfAbsent in original evidence order.
    let mut head = HashMap::<i32, usize>::with_capacity(len);
    let mut prev = Vec::with_capacity(len);
    let mut keys = Vec::with_capacity(len);
    for i in 0..len {
        let read = readAt(i)?;
        let hash = read.hashCode().map_err(sam_error)?;
        let mut next = head.get(&hash).copied();
        let mut first = i;
        while let Some(j) = next {
            if read.equals(readAt(j)?).map_err(sam_error)? {
                first = j;
                break;
            }
            next = prev[j];
        }
        latest.push(i);
        if first == i {
            prev.push(head.insert(hash, i));
        } else {
            // fillEvidenceToIndexCache puts every record. The last equal
            // record supplies the likelihood for all equal records.
            latest[first] = i;
            prev.push(None);
        }
        keys.push(ReadKey { hash, first });
    }
    Ok((keys, latest))
}

fn byKey<K: JavaHash + JavaEq>(
    keys: impl IntoIterator<Item = K>,
) -> HtsResult<JavaMap<K, Vec<usize>>> {
    let mut groups = JavaMap::new();
    for (i, key) in keys.into_iter().enumerate() {
        let group = groups
            .computeIfAbsent(key, |_| Some(Vec::new()))
            .map_err(internal)?
            .expect("non-null evidence group");
        group.push(i);
    }
    Ok(groups)
}

/// Assumes the sample's evidence-index cache corresponds to the supplied
/// immutable reads. All groups retain input order within each fragment.
pub fn groupEvidence<'a>(
    reads: &'a [SAMRecord],
    matrix: LikelihoodMatrix<'_>,
    isNaturalLog: bool,
    independentMates: bool,
    mut warn: impl FnMut(&str),
) -> HtsResult<GroupedEvidence<'a>> {
    if reads.len() != matrix.evidenceCount() as usize {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "Evidence count must match the source matrix",
        ));
    }
    let byName;
    let byRead;
    let keys;
    let latest;
    let groups: Vec<&Vec<usize>> = if independentMates {
        (keys, latest) = identify(reads)?;
        byRead = byKey(keys.iter().copied())?;
        byRead.values().map_err(internal)?.collect()
    } else {
        if reads.iter().any(|r| r.getReadName().is_none()) {
            return Err(exception(
                "java.lang.NullPointerException",
                "element cannot be mapped to a null key",
            ));
        }
        byName = byKey(reads.iter().map(|r| r.getReadName().expect("non-null key")))?;
        (keys, latest) = identify(reads)?;
        byName.values().map_err(internal)?.collect()
    };
    let mut likelihoods = vec![vec![0.0; groups.len()]; matrix.rows().len()];
    for (j, indices) in groups.iter().enumerate() {
        for (row, out) in matrix.rows().iter().zip(&mut likelihoods) {
            // The upstream comment mentions a maximum, but groupEvidence
            // starts at positive zero and adds the ordered log likelihoods.
            for &i in indices.iter() {
                out[j] += row[latest[keys[i].first]];
            }
        }
    }
    let mut fragments = Vec::with_capacity(groups.len());
    let mut members = Vec::with_capacity(2);
    for indices in groups {
        members.clear();
        members.extend(indices.iter().map(|&i| &reads[i]));
        fragments.push(Fragment::createAndAvoidFailure(&members, &mut warn)?);
    }
    Ok(GroupedEvidence {
        fragments,
        likelihoods,
        isNaturalLog,
    })
}

/// Ordered rows correspond to the keys of the new-to-old allele map. The
/// caller supplies the existing allele list's indexOfAllele, including the
/// haplotype-specific equality rules, once per site for all samples.
pub struct AlleleIndexMap {
    oldAlleleCount: usize,
    rows: Vec<Vec<usize>>,
}

pub fn newToOldAlleleIndexMap<A, R: IntoIterator<Item = A>>(
    oldAlleleCount: usize,
    alleles: impl IntoIterator<Item = R>,
    mut indexOfAllele: impl FnMut(&A) -> Option<usize>,
    mut describe: impl FnMut(&A) -> String,
) -> HtsResult<AlleleIndexMap> {
    let mut rows = Vec::new();
    for group in alleles {
        let mut row = Vec::new();
        for old in group {
            let Some(index) = indexOfAllele(&old).filter(|i| *i < oldAlleleCount) else {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "missing old allele {} in likelihood collection ",
                        describe(&old)
                    ),
                ));
            };
            row.push(index);
        }
        // BitSet.stream() retains each index once, in increasing order.
        // An old allele may still be referenced by multiple different rows.
        row.sort_unstable();
        row.dedup();
        rows.push(row);
    }
    Ok(AlleleIndexMap {
        oldAlleleCount,
        rows,
    })
}

fn marginalLikelihoodsDirect(
    values: &[Vec<f64>],
    count: usize,
    map: &AlleleIndexMap,
) -> HtsResult<Vec<Vec<f64>>> {
    if values.len() != map.oldAlleleCount || values.iter().any(|row| row.len() != count) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "Allele likelihood matrix dimensions do not match evidence and alleles",
        ));
    }
    let mut result = Vec::with_capacity(map.rows.len());
    for row in &map.rows {
        let Some((&first, rest)) = row.split_first() else {
            result.push(vec![f64::NEG_INFINITY; count]);
            continue;
        };
        let mut marginal = values[first].clone();
        for &index in rest {
            // DoubleStream.max uses Math.max, including NaNs and signed zero.
            for (x, &y) in marginal.iter_mut().zip(&values[index]) {
                *x = rupicard_jdk::java::lang::math::max_f64(*x, y);
            }
        }
        result.push(marginal);
    }
    Ok(result)
}

/// A sample of grouped Mutect evidence has no separately filtered reads.
/// Borrow the original fragments while retaining an independent column order.
pub struct MarginalizedEvidence<'group, 'read> {
    fragments: Vec<&'group Fragment<'read>>,
    likelihoods: Vec<Vec<f64>>,
    pub isNaturalLog: bool,
}

impl<'read> GroupedEvidence<'read> {
    pub fn marginalize<'group>(
        &'group self,
        map: &AlleleIndexMap,
    ) -> HtsResult<MarginalizedEvidence<'group, 'read>> {
        let likelihoods = marginalLikelihoodsDirect(&self.likelihoods, self.fragments.len(), map)?;
        Ok(MarginalizedEvidence {
            fragments: self.fragments.iter().collect(),
            likelihoods,
            isNaturalLog: self.isNaturalLog,
        })
    }
}

impl<'group, 'read> MarginalizedEvidence<'group, 'read> {
    pub fn evidence(&self) -> &[&'group Fragment<'read>] {
        &self.fragments
    }
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.likelihoods
    }

    pub fn retainEvidence(&mut self, mut keep: impl FnMut(&Fragment<'read>) -> bool) {
        let rows = &mut self.likelihoods;
        let mut retained = 0;
        let mut source = 0;
        self.fragments.retain(|&fragment| {
            let retain = keep(fragment);
            if retain {
                if source != retained {
                    for row in &mut *rows {
                        row[retained] = row[source];
                    }
                }
                retained += 1;
            }
            source += 1;
            retain
        });
        // Java stores NaNs beyond evidenceCount. No caller can address these
        // columns through the matrix API, so keep the live prefix only.
        for row in rows {
            row.truncate(retained);
        }
    }

    pub fn retainOverlap(&mut self, interval: &crate::simple_interval::SimpleInterval) {
        self.retainEvidence(|fragment| interval.overlaps(Some(fragment.interval())));
    }
}

/// One sample of read evidence projected from haplotypes onto site alleles.
/// The active read list is independent. Java shares the filtered list with
/// the parent, so retaining evidence here must affect the next site too.
pub struct MarginalizedReads<'a> {
    parentValues: &'a [Vec<f64>],
    parentEvidence: &'a [usize],
    values: Vec<Vec<f64>>,
    evidence: Vec<usize>,
    filtered: &'a mut Vec<usize>,
    pub isNaturalLog: bool,
}

impl SampleEvidenceLikelihoods {
    /// Resume a sample whose active and filtered indices refer to the same
    /// underlying read collection, without reassigning read identities.
    pub fn fromEvidence(
        values: Vec<Vec<f64>>,
        evidence: Vec<usize>,
        filtered: Vec<usize>,
        reference: Option<usize>,
    ) -> HtsResult<Self> {
        if values.iter().any(|row| row.len() != evidence.len())
            || reference.is_some_and(|r| r >= values.len())
        {
            return Err(crate::failure::Failure(
                3,
                "Invalid sample likelihood dimensions or reference allele index".into(),
            ));
        }
        Ok(Self {
            values,
            evidence,
            filtered,
            reference,
        })
    }
    pub fn marginalize(
        &mut self,
        map: &AlleleIndexMap,
        isNaturalLog: bool,
    ) -> HtsResult<MarginalizedReads<'_>> {
        Ok(MarginalizedReads {
            parentValues: &self.values,
            parentEvidence: &self.evidence,
            values: marginalLikelihoodsDirect(&self.values, self.evidence.len(), map)?,
            evidence: self.evidence.clone(),
            filtered: &mut self.filtered,
            isNaturalLog,
        })
    }
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl MarginalizedReads<'_> {
    /// AlleleLikelihoods.contaminationDownsampling for one sample. Called
    /// before NON_REF is appended, in the engine's sample-list order.
    pub(crate) fn contaminationDownsampling<R: std::borrow::Borrow<SAMRecord>>(
        &mut self,
        alleles: &[ruhtsjdk::htsjdk::variant::variantcontext::Allele],
        reads: &[R],
        fraction: f64,
        random: &mut commons_math::random::Well19937c,
    ) -> HtsResult<()> {
        use crate::allele_biased_downsampling_utils_native::selectAlleleBiasedEvidence;
        if fraction.is_nan() || fraction <= 0.0 || self.evidence.is_empty() {
            return Ok(());
        }
        if self.values.len() != alleles.len() {
            return Err(internal("Inconsistent allele and likelihood counts"));
        }
        let n = self.evidence.len();
        let selected = if fraction >= 1.0 {
            // Every column is a removal candidate, including uninformative
            // evidence. Equality can still collapse several keys into one.
            None
        } else {
            // The Java map is insertion ordered. Search without reference
            // priority, retaining only the original informative columns.
            let rows: Vec<_> = self.values.iter().map(Vec::as_slice).collect();
            let mut groups = vec![Vec::new(); alleles.len()];
            for i in 0..n {
                let best = best::searchBestAllele(
                    &rows, i, None, LOG_10_INFORMATIVE_THRESHOLD, None,
                );
                if best.isInformative() {
                    if let Some(a) = best.allele {
                        groups[a].push(i);
                    }
                }
            }
            Some(selectAlleleBiasedEvidence(alleles, &groups, fraction, random)?)
        };
        // removeEvidence resolves each read in the active index, where
        // the last equal record wins. Do not filter by read name or ID.
        let (keys, latest) = identifyAt(n, |i| {
            reads.get(self.evidence[i])
                .map(<R as std::borrow::Borrow<SAMRecord>>::borrow)
                .ok_or_else(|| internal("Missing read for sample likelihood"))
        })?;
        let remove = if let Some(mut columns) = selected {
            for i in &mut columns {
                *i = latest[keys[*i].first];
            }
            columns.sort_unstable();
            columns.dedup();
            columns
        } else {
            (0..n).filter(|&i| latest[keys[i].first] == i).collect()
        };
        // These reads are removed from this event only. Keep the caller's
        // disqualified reads and the full parent matrix intact.
        if !remove.is_empty() {
            sample::compact(&mut self.evidence, &remove);
            for row in &mut self.values {
                sample::compact(row, &remove);
            }
        }
        Ok(())
    }
}

impl MarginalizedReads<'_> {
    pub fn evidence(&self) -> &[usize] {
        &self.evidence
    }
    pub fn filteredEvidence(&self) -> &[usize] {
        self.filtered
    }
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.values
    }
    pub fn sampleMatrix(&self) -> crate::genotyping_data::SampleMatrix<'_> {
        crate::genotyping_data::SampleMatrix {
            values: &self.values,
            evidenceCount: self.evidence.len(),
        }
    }

    pub fn retainEvidence(
        &mut self,
        mut predicate: impl FnMut(usize) -> HtsResult<bool>,
    ) -> HtsResult<()> {
        // Each predicate pass completes before changing its list. In contrast
        // with filterPoorlyModeledEvidence, removed reads are not appended to
        // the filtered list. Only the active prefix of each row is observable.
        let mut remove = Vec::new();
        for (i, &id) in self.evidence.iter().enumerate() {
            if !predicate(id)? {
                remove.push(i);
            }
        }
        if !remove.is_empty() {
            sample::compact(&mut self.evidence, &remove);
            for row in &mut self.values {
                sample::compact(row, &remove);
            }
            remove.clear();
        }
        for (i, &id) in self.filtered.iter().enumerate() {
            if !predicate(id)? {
                remove.push(i);
            }
        }
        if !remove.is_empty() {
            sample::compact(self.filtered, &remove);
        }
        Ok(())
    }
}

use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

/// The single-candidate addMissingAlleles path used by HaplotypeCaller.
/// Alleles and likelihood rows are in the same order for every sample.
pub fn addNonReferenceAllele(
    samples: &mut [MarginalizedReads<'_>],
    alleles: &mut Vec<Allele>,
    nonRefAllele: &Allele,
) -> HtsResult<()> {
    if nonRefAllele != &Allele::NON_REF_ALLELE {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "the non-ref allele is not valid",
        ));
    }
    if alleles.contains(nonRefAllele) {
        return Ok(());
    }
    if samples
        .iter()
        .any(|sample| sample.values.len() != alleles.len())
    {
        return Err(crate::failure::Failure(
            3,
            "Inconsistent allele or evidence dimensions".into(),
        ));
    }
    let index = alleles.len();
    alleles.push(nonRefAllele.clone());
    for sample in samples.iter_mut() {
        sample
            .values
            .push(vec![f64::NEG_INFINITY; sample.evidence.len()]);
    }
    updateNonRefValues(samples, index, alleles, None);
    Ok(())
}

/// None considers the full allele list. A restricted list selects candidates
/// for the median only, never for the best-allele search.
pub fn updateNonRefAlleleLikelihoods(
    samples: &mut [MarginalizedReads<'_>],
    alleles: &[Allele],
    allelesToConsider: Option<&[Allele]>,
) -> HtsResult<()> {
    let Some(index) = alleles.iter().position(|a| a == &Allele::NON_REF_ALLELE) else {
        return Ok(());
    };
    if samples
        .iter()
        .any(|sample| sample.values.len() != alleles.len())
    {
        return Err(crate::failure::Failure(
            3,
            "Inconsistent allele or evidence dimensions".into(),
        ));
    }
    updateNonRefValues(samples, index, alleles, allelesToConsider);
    Ok(())
}

fn updateNonRefValues(
    samples: &mut [MarginalizedReads<'_>],
    nonRefAlleleIndex: usize,
    alleles: &[Allele],
    allelesToConsider: Option<&[Allele]>,
) {
    let nonSymbolicAlleleCount = alleles.len() - 1;
    let mut qualified = Vec::with_capacity(nonSymbolicAlleleCount);
    let median = commons_math::inference::Percentile::new(50.0).expect("valid percentile");
    let candidates = (0..alleles.len())
        .filter(|&i| {
            i != nonRefAlleleIndex
                && allelesToConsider.is_none_or(|subset| subset.contains(&alleles[i]))
        })
        .collect::<Vec<_>>();
    for sample in samples {
        let rows = &mut sample.values;
        for r in 0..sample.evidence.len() {
            // searchBestAllele(s,r,true) starts at row zero with strict
            // comparisons. An initial NaN survives, as do signed-zero ties.
            let mut best = rows[0][r];
            for row in &rows[1..] {
                if row[r] > best {
                    best = row[r];
                }
            }
            qualified.clear();
            for &i in &candidates {
                let value = rows[i][r];
                if value < best {
                    qualified.push(value);
                }
            }
            qualified.sort_unstable_by(f64::total_cmp);
            // Commons Math LEGACY interpolates lower + d * (upper - lower),
            // even for d=0. This matters for non-finite likelihoods.
            let value = median.evaluate_sorted(&qualified);
            rows[nonRefAlleleIndex][r] = if !value.is_nan() {
                value
            } else if nonSymbolicAlleleCount <= 1 {
                f64::NAN
            } else {
                best
            };
        }
    }
}

impl AlleleIndexMap {
    pub(crate) fn numberOfAlleles(&self) -> usize {
        self.rows.len()
    }
}

impl MarginalizedReads<'_> {
    /// Recalculate an annotation projection from the original haplotypes.
    /// The filtered list remains shared with the same parent sample.
    pub(crate) fn remarginalize(&mut self, map: &AlleleIndexMap) -> HtsResult<()> {
        self.values = marginalLikelihoodsDirect(self.parentValues, self.parentEvidence.len(), map)?;
        self.evidence.clear();
        self.evidence.extend_from_slice(self.parentEvidence);
        Ok(())
    }

    /// HC supplies evidence in sample order, with each ID referring to the
    /// full read slice for this sample. Only a nonempty addition causes Java
    /// to resolve the active reads' hash codes and equality.
    pub fn addEvidence(
        &mut self,
        reads: &[SAMRecord],
        newSampleEvidence: &[usize],
        initialLikelihood: f64,
    ) -> HtsResult<()> {
        self.addEvidenceFromReads(reads, newSampleEvidence, initialLikelihood)
    }

    /// A caller may hold both borrowed and realigned reads. Resolve the
    /// SAM record only when comparing evidence, retaining the same IDs.
    pub(crate) fn addEvidenceFromReads<R: std::borrow::Borrow<SAMRecord>>(
        &mut self,
        reads: &[R],
        newSampleEvidence: &[usize],
        initialLikelihood: f64,
    ) -> HtsResult<()> {
        if newSampleEvidence.is_empty() {
            return Ok(());
        }
        let oldEvidenceCount = self.evidence.len();
        if let Err(error) = self.appendEvidence(reads, newSampleEvidence) {
            self.evidence.truncate(oldEvidenceCount);
            return Err(error);
        }
        for row in &mut self.values {
            row.resize(self.evidence.len(), initialLikelihood);
        }
        Ok(())
    }

    fn appendEvidence<R: std::borrow::Borrow<SAMRecord>>(
        &mut self,
        reads: &[R],
        newSampleEvidence: &[usize],
    ) -> HtsResult<()> {
        let oldEvidenceCount = self.evidence.len();
        let capacity = oldEvidenceCount + newSampleEvidence.len();
        // This index never determines iteration order. Equal records keep
        // their old columns, including any duplicates already present.
        let mut head = HashMap::<i32, usize>::with_capacity(capacity);
        let mut previous = Vec::with_capacity(capacity);
        let readAt = |id: usize| {
            reads.get(id)
                .map(<R as std::borrow::Borrow<SAMRecord>>::borrow)
                .ok_or_else(|| crate::failure::Failure(3, "Missing read for sample likelihood".into()))
        };
        for (column, &id) in self.evidence.iter().enumerate() {
            previous.push(head.insert(readAt(id)?.hashCode().map_err(sam_error)?, column));
        }
        'insert: for &id in newSampleEvidence {
            let read = readAt(id)?;
            let hash = read.hashCode().map_err(sam_error)?;
            let mut slot = head.get(&hash).copied();
            while let Some(column) = slot {
                if read
                    .equals(readAt(self.evidence[column])?)
                    .map_err(sam_error)?
                {
                    continue 'insert;
                }
                slot = previous[column];
            }
            previous.push(head.insert(hash, self.evidence.len()));
            self.evidence.push(id);
        }
        Ok(())
    }
}

#[path = "best.rs"]
mod best;
pub use best::{BestAllele, LOG_10_INFORMATIVE_THRESHOLD};

/// Ties favor the reference. The final BestAllele.isInformative() keeps
/// its fixed log10 threshold even for a natural-log input.
pub fn bestAllelesBreakingTies<'a>(
    matrix: LikelihoodMatrix<'a>,
    reference: Option<usize>,
    isNaturalLog: bool,
) -> impl Iterator<Item = BestAllele> + 'a {
    let threshold = if isNaturalLog {
        LOG_10_INFORMATIVE_THRESHOLD * std::f64::consts::LN_10
    } else {
        LOG_10_INFORMATIVE_THRESHOLD
    };
    let rows = matrix.rows();
    (0..matrix.evidenceCount() as usize)
        .map(move |r| best::searchBestAllele(rows, r, reference, threshold, None))
}

/// Haplotype alignment uses a priority per row instead of a reference
/// index. The matrix and tie search are shared with the other annotations.
pub fn bestAllelesBreakingTiesWithPriorities<'a>(
    matrix: LikelihoodMatrix<'a>,
    priorities: &'a [f64],
    isNaturalLog: bool,
) -> HtsResult<impl Iterator<Item = BestAllele> + 'a> {
    if priorities.len() != matrix.rows().len() {
        return Err(internal("Haplotype priority count differs from likelihoods"));
    }
    let threshold = if isNaturalLog {
        LOG_10_INFORMATIVE_THRESHOLD * std::f64::consts::LN_10
    } else {
        LOG_10_INFORMATIVE_THRESHOLD
    };
    let rows = matrix.rows();
    Ok((0..matrix.evidenceCount() as usize)
        .map(move |r| best::searchBestAllele(rows, r, None, threshold, Some(priorities))))
}
