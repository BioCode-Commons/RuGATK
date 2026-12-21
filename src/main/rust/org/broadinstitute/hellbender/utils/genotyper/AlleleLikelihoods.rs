//! GATK 4.7.0.0 evidence counts and default reference-priority allele assignment.
#![allow(non_snake_case)]

use jni::{
    errors::{Error, Result},
    objects::{GlobalRef, JFieldID, JObject, JObjectArray},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::sync::OnceLock;

// Outside the range of Java's signed int sum. The JVM then calls the original
// JDK Stream chain, including its exact virtual callbacks and exceptions.
pub const USE_JDK_STREAM: i64 = i64::MIN;

struct ArrayListLayout {
    class: GlobalRef,
    size: JFieldID,
    elements: JFieldID,
    modifications: JFieldID,
}

fn discover(env: &mut JNIEnv) -> Result<ArrayListLayout> {
    let array = env.find_class("java/util/ArrayList")?;
    let parent = env.find_class("java/util/AbstractList")?;
    Ok(ArrayListLayout {
        class: env.new_global_ref(&array)?,
        size: env.get_field_id(&array, "size", "I")?,
        elements: env.get_field_id(&array, "elementData", "[Ljava/lang/Object;")?,
        modifications: env.get_field_id(parent, "modCount", "I")?,
    })
}

fn layout(env: &mut JNIEnv) -> Result<Option<&'static ArrayListLayout>> {
    static LAYOUT: OnceLock<Option<ArrayListLayout>> = OnceLock::new();
    if let Some(ready) = LAYOUT.get() {
        return Ok(ready.as_ref());
    }
    // A compatible Java runtime may implement the public ArrayList contract
    // with different private fields. In that case use its original Stream.
    let resolved = match discover(env) {
        Ok(fields) => Some(fields),
        Err(Error::FieldNotFound { .. }) => None,
        Err(Error::JavaException) => {
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&cause, "java/lang/NoSuchFieldError")? {
                env.throw(cause)?;
                return Err(Error::JavaException);
            }
            None
        }
        Err(error) => return Err(error),
    };
    let _ = LAYOUT.set(resolved);
    Ok(LAYOUT
        .get()
        .expect("initialized bootstrap ArrayList layout")
        .as_ref())
}

impl ArrayListLayout {
    fn exact(&self, env: &mut JNIEnv, object: &JObject, release: bool) -> Result<bool> {
        if object.is_null() {
            return Ok(false);
        }
        let observed = env.get_object_class(object)?;
        let exact = env.is_same_object(&observed, self.class.as_obj())?;
        if release {
            env.delete_local_ref(observed)?;
        }
        Ok(exact)
    }
    fn size(&self, env: &mut JNIEnv, object: &JObject) -> Result<i32> {
        env.get_field_unchecked(object, self.size, ReturnType::Primitive(Primitive::Int))?
            .i()
    }
    fn modifications(&self, env: &mut JNIEnv, object: &JObject) -> Result<i32> {
        env.get_field_unchecked(
            object,
            self.modifications,
            ReturnType::Primitive(Primitive::Int),
        )?
        .i()
    }
}

pub fn evidenceCount(env: &mut JNIEnv, by_sample: &JObject) -> Result<i64> {
    if by_sample.is_null() {
        return Ok(USE_JDK_STREAM);
    }
    let Some(fields) = layout(env)? else {
        return Ok(USE_JDK_STREAM);
    };
    if !fields.exact(env, by_sample, false)? {
        return Ok(USE_JDK_STREAM);
    }
    let before = fields.modifications(env, by_sample)?;
    let n = fields.size(env, by_sample)?;
    let raw = env
        .get_field_unchecked(by_sample, fields.elements, ReturnType::Object)?
        .l()?;
    if raw.is_null() {
        return Ok(USE_JDK_STREAM);
    }
    let array = JObjectArray::from(raw);
    if n < 0 || n > env.get_array_length(&array)? {
        return Ok(USE_JDK_STREAM);
    }
    let mut sum = 0_i32;
    // The inner list's length is the number of reads. No read is visited,
    // copied, dereferenced or converted to a Rust collection.
    // JNI frees local references together when evidenceCount returns. For
    // small sample sets, that frame stays below its 16 guaranteed slots.
    // Larger sets release the two per-sample references as they iterate.
    let release = n > 3;
    for index in 0..n {
        let sample = env.get_object_array_element(&array, index)?;
        if !fields.exact(env, &sample, release)? {
            return Ok(USE_JDK_STREAM);
        }
        sum = sum.wrapping_add(fields.size(env, &sample)?);
        if release {
            env.delete_local_ref(sample)?;
        }
    }
    if fields.modifications(env, by_sample)? != before {
        return Ok(USE_JDK_STREAM);
    }
    Ok(i64::from(sum))
}

use crate::likelihood_matrix::LikelihoodMatrix;

pub const LOG_10_INFORMATIVE_THRESHOLD: f64 = 0.2;

#[derive(Clone, Copy, Debug)]
pub struct BestAllele {
    pub allele: Option<usize>,
    pub second_best_allele: Option<usize>,
    pub likelihood: f64,
    pub secondBestLikelihood: f64,
    pub confidence: f64,
}

impl BestAllele {
    pub fn isInformative(&self) -> bool {
        // This test always uses the log10 constant, even on natural-log matrices.
        self.confidence > LOG_10_INFORMATIVE_THRESHOLD
    }
}

/// As in AlleleLikelihoods, the tie threshold follows the matrix scale.
/// The later isInformative() check has its own fixed log10 threshold.
fn getInformativeThreshold(env: &mut JNIEnv, isNaturalLog: bool) -> Result<f64> {
    let threshold = if isNaturalLog {
        static NATURAL_LOG_INFORMATIVE_THRESHOLD: OnceLock<f64> = OnceLock::new();
        if let Some(value) = NATURAL_LOG_INFORMATIVE_THRESHOLD.get() {
            *value
        } else {
            let value =
                LOG_10_INFORMATIVE_THRESHOLD * crate::natural_log_utils::unary(env, "log", 10.0)?;
            *NATURAL_LOG_INFORMATIVE_THRESHOLD.get_or_init(|| value)
        }
    } else {
        LOG_10_INFORMATIVE_THRESHOLD
    };
    Ok(threshold)
}

pub fn bestAllelesBreakingTiesWithPriorities<'a>(
    env: &mut JNIEnv,
    matrix: LikelihoodMatrix<'a>,
    priorities: &'a [f64],
    isNaturalLog: bool,
) -> crate::reference_types::HtsResult<impl Iterator<Item = BestAllele> + 'a> {
    if matrix.rows().len() != priorities.len() {
        return Err(crate::reference_types::Failure(
            3,
            "Mismatched allele priorities and likelihood rows".into(),
        ));
    }
    let threshold = getInformativeThreshold(env, isNaturalLog)?;
    let rows = matrix.rows();
    Ok((0..matrix.evidenceCount() as usize)
        .map(move |r| searchBestAllele(rows, r, None, threshold, Some(priorities))))
}
/// Default reference-priority overload for one sample. Evidence index is
/// the position in the returned iterator. Allele indices refer to matrix rows.
pub fn bestAllelesBreakingTies<'a>(
    env: &mut JNIEnv,
    matrix: LikelihoodMatrix<'a>,
    reference: Option<usize>,
    isNaturalLog: bool,
) -> Result<impl Iterator<Item = BestAllele> + 'a> {
    let threshold = getInformativeThreshold(env, isNaturalLog)?;
    let rows = matrix.rows();
    Ok((0..matrix.evidenceCount() as usize)
        .map(move |r| searchBestAllele(rows, r, reference, threshold, None)))
}

fn searchBestAllele(
    rows: &[&[f64]],
    r: usize,
    reference: Option<usize>,
    threshold: f64,
    priorities: Option<&[f64]>,
) -> BestAllele {
    if rows.is_empty() {
        return BestAllele {
            allele: None,
            second_best_allele: None,
            likelihood: f64::NEG_INFINITY,
            secondBestLikelihood: f64::NEG_INFINITY,
            confidence: 0.0,
        };
    }
    let mut best = 0;
    let mut second = 0;
    let mut top = rows[0][r];
    let mut runner_up = f64::NEG_INFINITY;
    for (a, row) in rows.iter().enumerate().skip(1) {
        let candidate = row[r];
        if candidate > top {
            second = best;
            best = a;
            runner_up = top;
            top = candidate;
        } else if candidate > runner_up {
            second = a;
            runner_up = candidate;
        }
    }
    // Compare every candidate to the initial maximum even after switching
    // the winner. Re-read both selected scores only after the priority pass.
    if top - runner_up < threshold {
        if let Some(priority) = priorities {
            for (a, row) in rows.iter().enumerate() {
                if a == best || top - row[r] > threshold {
                    continue;
                }
                if priority[a] > priority[best] {
                    second = best;
                    best = a;
                } else if priority[a] > priority[second] {
                    second = a;
                }
            }
        } else if let Some(a) = reference.filter(|&a| a != best && a < rows.len()) {
            let difference = top - rows[a][r];
            if difference <= threshold || difference.is_nan() {
                second = best;
                best = a;
            }
        }
    }
    let likelihood = rows[best][r];
    let secondBestLikelihood = if second == best {
        f64::NEG_INFINITY
    } else {
        rows[second][r]
    };
    BestAllele {
        allele: Some(best),
        second_best_allele: Some(second),
        likelihood,
        secondBestLikelihood,
        confidence: if likelihood == secondBestLikelihood {
            0.0
        } else {
            likelihood - secondBestLikelihood
        },
    }
}

pub(crate) struct SingletonAlleleIndices {
    pub rows: Vec<usize>,
    pub slots: Vec<i32>,
    pub reference: Option<usize>,
}

/// Specialization of marginalize for each selected allele mapping to itself.
/// A maximum over a singleton returns the original value, including signed zero.
pub(crate) fn singletonAlleleIndices(
    env: &mut JNIEnv,
    selected: &JObject,
    available: &JObject,
) -> crate::reference_types::HtsResult<SingletonAlleleIndices> {
    use crate::{
        instance_method::invoke,
        reference_types::{text, Failure, HtsResult},
    };
    env.with_local_frame(12,|env|->HtsResult<_>{
   let map=env.new_object("java/util/HashMap","()V",&[])?;
   let n=invoke!(env,selected,"size","()I",&[])?.i()?;
   for i in 0..n{
      env.with_local_frame(6,|env|->HtsResult<()>{
        let key=invoke!(env,selected,"get","(I)Ljava/lang/Object;",&[i.into()])?.l()?;
        let old=invoke!(env,&map,"putIfAbsent","(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",&[(&key).into(),(&key).into()])?.l()?;
        if !old.is_null(){
          let allele=text(env,&key,"toString")?;
          let msg=format!("Duplicate key {allele} (attempted merging values [{allele}] and [{allele}])");
          return Err(Failure(3,format!("java.lang.IllegalStateException: {msg}")));
        }
        Ok(())
      })?;
   }
   let set=invoke!(env,&map,"keySet","()Ljava/util/Set;",&[])?.l()?;
   let keys=JObjectArray::from(invoke!(env,&set,"toArray","()[Ljava/lang/Object;",&[])?.l()?);
   let mut rows=Vec::with_capacity(n as usize);
   let mut slots=Vec::with_capacity(n as usize);
   let mut reference=None;
   for i in 0..n{
     let key=env.get_object_array_element(&keys,i)?;
     let key=env.auto_local(key);
     let row=invoke!(env,available,"indexOf","(Ljava/lang/Object;)I",&[(&*key).into()])?.i()?;
     if row<0{
       let name=text(env,&key,"toString")?;
       return Err(Failure(3,format!("java.lang.IllegalArgumentException: missing old allele {name} in likelihood collection ")));
     }
     if invoke!(env,&*key,"isReference","()Z",&[])?.z()?{reference=Some(rows.len());}
     rows.push(row as usize);
     slots.push(invoke!(env,selected,"indexOf","(Ljava/lang/Object;)I",&[(&*key).into()])?.i()?);
   }
   Ok(SingletonAlleleIndices{rows,slots,reference})
 })
}

/// A sample view of an AlleleLikelihoods. The List<Allele> uses the row
/// order of the matrix, not necessarily the order of the final variant.
pub struct SampleLikelihoods<'a, 'j> {
    pub sample: &'a str,
    pub alleles: &'a JObject<'j>,
    pub matrix: LikelihoodMatrix<'a>,
    pub natural_log: bool,
}

impl SampleLikelihoods<'_, '_> {
    pub(crate) fn validateSample(
        &self,
        env: &mut JNIEnv,
        genotype: &JObject,
    ) -> crate::reference_types::HtsResult<()> {
        let name = crate::reference_types::text(env, genotype, "getSampleName")?;
        if self.sample != name {
            return Err(crate::reference_types::Failure(
                3,
                "java.lang.IllegalArgumentException: the index cannot be negative: -1".into(),
            ));
        }
        Ok(())
    }
}

/// An owned sample matrix. Evidence indices refer to the caller's original
/// read list, including repeated records, and survive successive filters.
pub struct SampleEvidenceLikelihoods {
    values: Vec<Vec<f64>>,
    evidence: Vec<usize>,
    filtered: Vec<usize>,
    reference: Option<usize>,
}

impl SampleEvidenceLikelihoods {
    pub fn new(
        values: Vec<Vec<f64>>,
        evidence_count: usize,
        reference: Option<usize>,
    ) -> crate::reference_types::HtsResult<Self> {
        if values.iter().any(|row| row.len() != evidence_count)
            || reference.is_some_and(|r| r >= values.len())
        {
            return Err(crate::reference_types::Failure(
                3,
                "Invalid sample likelihood dimensions or reference allele index".into(),
            ));
        }
        Ok(Self {
            values,
            evidence: (0..evidence_count).collect(),
            filtered: Vec::new(),
            reference,
        })
    }
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.values
    }
    pub fn evidence(&self) -> &[usize] {
        &self.evidence
    }
    pub fn filteredEvidence(&self) -> &[usize] {
        &self.filtered
    }

    pub fn normalizeLikelihoods(
        &mut self,
        maximumLikelihoodDifferenceCap: f64,
        symmetricallyNormalizeAllelesToReference: bool,
    ) -> crate::reference_types::HtsResult<()> {
        if maximumLikelihoodDifferenceCap >= 0.0 || maximumLikelihoodDifferenceCap.is_nan() {
            return Err(crate::reference_types::Failure(3,"java.lang.IllegalArgumentException: the minimum reference likelihood fall must be negative".into()));
        }
        if maximumLikelihoodDifferenceCap == f64::NEG_INFINITY || self.values.len() < 2 {
            return Ok(());
        }
        for r in 0..self.evidence.len() {
            self.normalizeLikelihoodsPerEvidence(
                r,
                maximumLikelihoodDifferenceCap,
                symmetricallyNormalizeAllelesToReference,
            );
        }
        Ok(())
    }
    fn normalizeLikelihoodsPerEvidence(&mut self, r: usize, cap: f64, canBeReference: bool) {
        // This search has no tie-breaking priorities, unlike annotation assignment.
        let first = usize::from(!canBeReference && self.reference == Some(0));
        let mut best = self.values[first][r];
        for (a, row) in self.values.iter().enumerate().skip(first + 1) {
            if (canBeReference || self.reference != Some(a)) && row[r] > best {
                best = row[r];
            }
        }
        let floor = best + cap;
        for row in &mut self.values {
            if row[r] < floor {
                row[r] = floor;
            }
        }
    }

    fn maximumLikelihoodOverAllAlleles(&self, r: usize) -> f64 {
        let mut maximum = f64::NEG_INFINITY;
        for row in &self.values {
            if row[r] > maximum {
                maximum = row[r];
            }
        }
        maximum
    }
    pub fn filterPoorlyModeledEvidence(
        &mut self,
        mut log10MinTrueLikelihood: impl FnMut(usize) -> crate::reference_types::HtsResult<f64>,
    ) -> crate::reference_types::HtsResult<()> {
        if self.values.is_empty() {
            return Err(crate::reference_types::Failure(3,"java.lang.IllegalArgumentException: unsupported for read-likelihood collections with no alleles".into()));
        }
        // Evaluate the whole sample before changing either evidence list.
        let mut remove = Vec::new();
        for (r, &read) in self.evidence.iter().enumerate() {
            if self.maximumLikelihoodOverAllAlleles(r) < log10MinTrueLikelihood(read)? {
                remove.push(r);
            }
        }
        self.removeEvidenceByIndex(&remove);
        Ok(())
    }
    fn removeEvidenceByIndex(&mut self, remove: &[usize]) {
        if remove.is_empty() {
            return;
        }
        self.filtered
            .extend(remove.iter().map(|&i| self.evidence[i]));
        fn compact<T: Copy>(values: &mut Vec<T>, remove: &[usize]) {
            let mut write = remove[0];
            for (i, &r) in remove.iter().enumerate() {
                let end = remove.get(i + 1).copied().unwrap_or(values.len());
                values.copy_within(r + 1..end, write);
                write += end - r - 1;
            }
            values.truncate(write);
        }
        compact(&mut self.evidence, remove);
        for row in &mut self.values {
            compact(row, remove);
        }
    }
}

use crate::{
    assembly_result::SharedHaplotype,
    haplotype_caller_genotyping_engine::AlleleMapper,
    reference_types::{Failure, HtsResult},
};

impl SampleEvidenceLikelihoods {
    /// Restore selected evidence columns without renumbering the original records.
    pub fn fromEvidence(
        values: Vec<Vec<f64>>,
        evidence: Vec<usize>,
        filtered: Vec<usize>,
        reference: Option<usize>,
    ) -> HtsResult<Self> {
        if values.iter().any(|row| row.len() != evidence.len())
            || reference.is_some_and(|r| r >= values.len())
        {
            return Err(Failure(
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
}

pub struct MarginalizedSample<'a> {
    pub values: Vec<Vec<f64>>,
    pub evidence: Vec<usize>,
    pub filtered: &'a [usize],
}
pub struct MarginalizedLikelihoods<'a> {
    pub alleles: Vec<GlobalRef>,
    pub samples: Vec<MarginalizedSample<'a>>,
    pub isNaturalLog: bool,
}

fn newToOldAlleleIndexMap(
    env: &mut JNIEnv,
    old: &[SharedHaplotype],
    mapper: &AlleleMapper,
) -> HtsResult<Vec<Vec<usize>>> {
    use std::rc::Rc;
    let mut positions = std::collections::HashMap::with_capacity(old.len());
    for (index, h) in old.iter().enumerate() {
        positions.entry(Rc::as_ptr(h)).or_insert(index);
    }
    let mut groups = Vec::with_capacity(mapper.len());
    for (allele, haps) in mapper {
        if allele.as_obj().is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        let mut indices = Vec::with_capacity(haps.len());
        for h in haps {
            let ix = positions.get(&Rc::as_ptr(h)).copied().or_else(|| {
                old.iter()
                    .position(|candidate| h.borrow().equals(&candidate.borrow()))
            });
            let Some(index) = ix else {
                let name = h.borrow().toString(env)?;
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: missing old allele {name} in likelihood collection ")));
            };
            indices.push(index);
        }
        // BitSet.stream() returns each old allele once, in ascending index order.
        indices.sort_unstable();
        indices.dedup();
        groups.push(indices);
    }
    Ok(groups)
}

fn marginalLikelihoodsDirect(
    env: &mut JNIEnv,
    old: &SampleEvidenceLikelihoods,
    oldAlleleCount: usize,
    groups: &[Vec<usize>],
) -> HtsResult<Vec<Vec<f64>>> {
    if old.values.len() != oldAlleleCount {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: allele count differs from likelihood matrix"
                .into(),
        ));
    }
    let count = old.evidence.len();
    env.with_local_frame(4, |env| -> HtsResult<_> {
        let mut max = None;
        let mut result = Vec::with_capacity(groups.len());
        for group in groups {
            let Some((&first, others)) = group.split_first() else {
                result.push(vec![f64::NEG_INFINITY; count]);
                continue;
            };
            if others.is_empty() || count == 0 {
                result.push(old.values[first].clone());
                continue;
            }
            if max.is_none() {
                let math = env.find_class("java/lang/Math")?;
                let id = env.get_static_method_id(&math, "max", "(DD)D")?;
                max = Some((math, id));
            }
            let mut row = Vec::with_capacity(count);
            if let Some((math, id)) = &max {
                for (r, &initial) in old.values[first].iter().enumerate() {
                    let mut best = initial;
                    for &a in others {
                        // DoubleStream.max folds with Math.max. Preserve NaN and signed zero.
                        let args = [
                            jni::sys::jvalue { d: best },
                            jni::sys::jvalue { d: old.values[a][r] },
                        ];
                        // SAFETY: Math remains live in this frame. The method was looked up on
                        // that class with descriptor (DD)D, matching both arguments and result.
                        best = unsafe {
                            env.call_static_method_unchecked(
                                math,
                                *id,
                                ReturnType::Primitive(Primitive::Double),
                                &args,
                            )
                        }?
                        .d()?;
                    }
                    row.push(best);
                }
            }
            result.push(row);
        }
        Ok(result)
    })
}

/// HC changes the haplotypes in place before marginalizing identical sequences.
/// Rows follow the old order and the filtered evidence remains attached.
#[cfg(feature = "jdk-math")]
pub(crate) fn marginalizeHaplotypes(
    env: &mut JNIEnv,
    source: &mut [SampleEvidenceLikelihoods],
    haplotypes: &[SharedHaplotype],
    bySequence: Vec<(usize, Vec<usize>)>,
) -> HtsResult<Vec<SharedHaplotype>> {
    let (alleles, groups): (Vec<_>, Vec<_>) = bySequence
        .into_iter()
        .map(|(key, members)| (haplotypes[key].clone(), members))
        .unzip();
    let reference = alleles.iter().position(|a| a.borrow().isReference());
    // Members occur in ascending index order as in BitSet.stream().
    let unchanged = groups.len() == haplotypes.len()
        && groups.iter().enumerate().all(|(i, g)| g.as_slice() == [i]);
    for sample in source {
        if !unchanged {
            sample.values = marginalLikelihoodsDirect(env, sample, haplotypes.len(), &groups)?;
        }
        sample.reference = reference;
    }
    Ok(alleles)
}

/// HC's haplotype-to-allele projection. Sample positions and the filtered
/// evidence lists belong to the source. Active evidence columns are copied.
pub fn marginalize<'a>(
    env: &mut JNIEnv,
    oldAlleles: &[SharedHaplotype],
    source: &'a [SampleEvidenceLikelihoods],
    mapper: &AlleleMapper,
    isNaturalLog: bool,
) -> HtsResult<MarginalizedLikelihoods<'a>> {
    let groups = newToOldAlleleIndexMap(env, oldAlleles, mapper)?;
    let alleles = mapper.iter().map(|(a, _)| a.clone()).collect();
    marginalizeByIndex(env, oldAlleles.len(), source, alleles, &groups, isNaturalLog)
}

/// Each group has the same ascending, unique indices as Java's BitSet.stream().
pub(crate) fn marginalizeByIndex<'a>(
    env: &mut JNIEnv,
    oldAlleleCount: usize,
    source: &'a [SampleEvidenceLikelihoods],
    alleles: Vec<GlobalRef>,
    groups: &[Vec<usize>],
    isNaturalLog: bool,
) -> HtsResult<MarginalizedLikelihoods<'a>> {
    let mut samples = Vec::with_capacity(source.len());
    for s in source {
        samples.push(MarginalizedSample {
            values: marginalLikelihoodsDirect(env, s, oldAlleleCount, groups)?,
            evidence: s.evidence.clone(),
            filtered: &s.filtered,
        });
    }
    Ok(MarginalizedLikelihoods {
        alleles,
        samples,
        isNaturalLog,
    })
}

use crate::instance_method::invoke;

/// Both projections expose active evidence and the physical rows separately.
/// HC retention may leave spare columns after the last active read.
trait NonRefSample {
    fn matrix(&mut self) -> (usize, &mut Vec<Vec<f64>>);
}

impl NonRefSample for MarginalizedSample<'_> {
    fn matrix(&mut self) -> (usize, &mut Vec<Vec<f64>>) {
        (self.evidence.len(), &mut self.values)
    }
}

impl NonRefSample for GenotypingSample<'_> {
    fn matrix(&mut self) -> (usize, &mut Vec<Vec<f64>>) {
        (self.evidence.len(), &mut self.values)
    }
}

struct NonRefLikelihoods<'a, S> {
    alleles: &'a mut Vec<GlobalRef>,
    samples: &'a mut [S],
}

impl<S: NonRefSample> NonRefLikelihoods<'_, S> {
    fn indexOfAllele(&self, env: &mut JNIEnv, key: &JObject) -> HtsResult<Option<usize>> {
        for (i, allele) in self.alleles.iter().enumerate() {
            if invoke!(
                env,
                key,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[allele.as_obj().into()]
            )?
            .z()?
            {
                return Ok(Some(i));
            }
        }
        Ok(None)
    }

    fn addNonReferenceAllele(&mut self, env: &mut JNIEnv, nonRefAllele: &JObject) -> HtsResult<()> {
        if nonRefAllele.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: non-ref allele cannot be null".into(),
            ));
        }
        let designated = crate::reference_confidence_utils::nonRefAllele(env)?;
        let designated = env.auto_local(designated);
        if !invoke!(
            env,
            nonRefAllele,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[(&*designated).into()]
        )?
        .z()?
        {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: the non-ref allele is not valid".into(),
            ));
        }
        if self.indexOfAllele(env, nonRefAllele)?.is_some() {
            return Ok(());
        }
        let added = env.new_global_ref(nonRefAllele)?;
        if self.addMissingAlleles(env, Some(&[added]), f64::NEG_INFINITY)? {
            self.updateNonRefAlleleLikelihoods(env)?;
        }
        Ok(())
    }

    fn addMissingAlleles(
        &mut self,
        env: &mut JNIEnv,
        candidateAlleles: Option<&[GlobalRef]>,
        defaultLikelihood: f64,
    ) -> HtsResult<bool> {
        let candidates = candidateAlleles.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: the candidateAlleles list cannot be null"
                    .into(),
            )
        })?;
        if candidates.is_empty() {
            return Ok(false);
        }
        let mut missing = Vec::new();
        for allele in candidates {
            if self.indexOfAllele(env, allele.as_obj())?.is_none() {
                missing.push(allele);
            }
        }
        if missing.is_empty() {
            return Ok(false);
        }
        let oldCount = self.alleles.len();
        let mut oldReference = false;
        for allele in self.alleles.iter() {
            if invoke!(env, allele.as_obj(), "isReference", "()Z", &[])?.z()? {
                oldReference = true;
                break;
            }
        }
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let old = env.new_object("java/util/ArrayList", "(I)V", &[(oldCount as i32).into()])?;
            let added = env.new_object(
                "java/util/ArrayList",
                "(I)V",
                &[(missing.len() as i32).into()],
            )?;
            for a in self.alleles.iter() {
                invoke!(
                    env,
                    &old,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[a.as_obj().into()]
                )?;
            }
            for a in &missing {
                invoke!(
                    env,
                    &added,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[a.as_obj().into()]
                )?;
            }
            // AlleleLikelihoods imports Commons Collections 3. ReferenceConfidenceUtils
            // uses the distinct Commons Collections 4 implementation.
            let union = env
                .call_static_method(
                    "org/apache/commons/collections/ListUtils",
                    "union",
                    "(Ljava/util/List;Ljava/util/List;)Ljava/util/List;",
                    &[(&old).into(), (&added).into()],
                )?
                .l()?;
            for i in oldCount..oldCount + missing.len() {
                let a = invoke!(
                    env,
                    &union,
                    "get",
                    "(I)Ljava/lang/Object;",
                    &[(i as i32).into()]
                )?
                .l()?;
                let a = env.auto_local(a);
                if self.indexOfAllele(env, &a)?.is_none() {
                    self.alleles.push(env.new_global_ref(&*a)?);
                }
            }
            Ok(())
        })?;
        if oldReference {
            for a in &missing {
                if invoke!(env, a.as_obj(), "isReference", "()Z", &[])?.z()? {
                    return Err(Failure(3,"java.lang.IllegalArgumentException: there can only be one reference allele".into()));
                }
            }
        }
        let initial = if defaultLikelihood == 0.0 {
            0.0
        } else {
            defaultLikelihood
        };
        for sample in self.samples.iter_mut() {
            let (width, values) = sample.matrix();
            let capacity = values.iter().map(Vec::len).min().unwrap_or(width);
            if capacity < width {
                return Err(Failure(
                    3,
                    "Inconsistent allele or evidence dimensions".into(),
                ));
            }
            values.resize_with(oldCount + missing.len(), || {
                let mut row = Vec::with_capacity(capacity);
                row.resize(width, initial);
                row.resize(capacity, f64::NAN);
                row
            });
        }
        Ok(true)
    }

    fn updateNonRefAlleleLikelihoods(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.updateNonRefAlleleLikelihoodsForAlleles(env, None)
    }

    fn updateNonRefAlleleLikelihoodsForAlleles(
        &mut self,
        env: &mut JNIEnv,
        allelesToConsider: Option<&JObject>,
    ) -> HtsResult<()> {
        env.with_local_frame(12, |env| -> HtsResult<()> {
            let nonref = crate::reference_confidence_utils::nonRefAllele(env)?;
            let Some(nonRefAlleleIndex) = self.indexOfAllele(env, &nonref)? else {
                return Ok(());
            };
            let count = self.alleles.len();
            let nonSymbolicAlleleCount = count - 1;
            let mut qualified = Vec::with_capacity(nonSymbolicAlleleCount);
            let buffer = env.new_double_array(nonSymbolicAlleleCount as i32)?;
            let median = env.new_object(
                "org/apache/commons/math3/stat/descriptive/rank/Median",
                "()V",
                &[],
            )?;
            let mut considered = vec![true; count];
            if let Some(alleles) = allelesToConsider {
                for (i, a) in self.alleles.iter().enumerate() {
                    if i != nonRefAlleleIndex {
                        considered[i] = invoke!(
                            env,
                            alleles,
                            "indexOf",
                            "(Ljava/lang/Object;)I",
                            &[a.as_obj().into()]
                        )?
                        .i()?
                            != -1;
                    }
                }
            }
            for sample in self.samples.iter_mut() {
                let (width, rows) = sample.matrix();
                if rows.len() < count || rows[..count].iter().any(|v| v.len() < width) {
                    return Err(Failure(
                        3,
                        "Inconsistent allele or evidence dimensions".into(),
                    ));
                }
                for r in 0..width {
                    // The no-priority search starts at allele zero. A NaN there must
                    // remain the winner, and an equal signed zero never displaces it.
                    let values = &rows[..count];
                    let mut best = values[0][r];
                    for row in &values[1..] {
                        if row[r] > best {
                            best = row[r];
                        }
                    }
                    qualified.clear();
                    for (i, row) in values.iter().enumerate() {
                        if i != nonRefAlleleIndex
                            && row[r] < best
                            && !row[r].is_nan()
                            && considered[i]
                        {
                            qualified.push(row[r]);
                        }
                    }
                    if !qualified.is_empty() {
                        env.set_double_array_region(&buffer, 0, &qualified)?;
                    }
                    let value = invoke!(
                        env,
                        &median,
                        "evaluate",
                        "([DII)D",
                        &[(&buffer).into(), 0.into(), (qualified.len() as i32).into()]
                    )?
                    .d()?;
                    rows[nonRefAlleleIndex][r] = if !value.is_nan() {
                        value
                    } else if nonSymbolicAlleleCount <= 1 {
                        f64::NAN
                    } else {
                        best
                    };
                }
            }
            Ok(())
        })
    }
}

/// The HC symbolic-allele step operates on either projection.
pub trait NonRefAlleleLikelihoods {
    fn addNonReferenceAllele(&mut self, env: &mut JNIEnv, nonRefAllele: &JObject) -> HtsResult<()>;
}

// Inherent methods keep the existing MarginalizedLikelihoods API usable
// without importing a trait. Only the projection borrows differ.
macro_rules! non_ref_methods {
    ($projection:ident, $sample:ident) => {
        impl NonRefAlleleLikelihoods for $projection<'_> {
            fn addNonReferenceAllele(
                &mut self,
                env: &mut JNIEnv,
                nonRefAllele: &JObject,
            ) -> HtsResult<()> {
                self.addNonReferenceAllele(env, nonRefAllele)
            }
        }

        impl<'a> $projection<'a> {
            fn nonRefMatrix(&mut self) -> NonRefLikelihoods<'_, $sample<'a>> {
                NonRefLikelihoods {
                    alleles: &mut self.alleles,
                    samples: &mut self.samples,
                }
            }

            pub fn addNonReferenceAllele(
                &mut self,
                env: &mut JNIEnv,
                nonRefAllele: &JObject,
            ) -> HtsResult<()> {
                self.nonRefMatrix().addNonReferenceAllele(env, nonRefAllele)
            }

            pub fn addMissingAlleles(
                &mut self,
                env: &mut JNIEnv,
                candidateAlleles: Option<&[GlobalRef]>,
                defaultLikelihood: f64,
            ) -> HtsResult<bool> {
                self.nonRefMatrix()
                    .addMissingAlleles(env, candidateAlleles, defaultLikelihood)
            }

            pub fn updateNonRefAlleleLikelihoods(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
                self.nonRefMatrix().updateNonRefAlleleLikelihoods(env)
            }

            pub fn updateNonRefAlleleLikelihoodsForAlleles(
                &mut self,
                env: &mut JNIEnv,
                allelesToConsider: Option<&JObject>,
            ) -> HtsResult<()> {
                self.nonRefMatrix()
                    .updateNonRefAlleleLikelihoodsForAlleles(env, allelesToConsider)
            }
        }
    };
}

non_ref_methods!(MarginalizedLikelihoods, MarginalizedSample);
non_ref_methods!(GenotypingLikelihoods, GenotypingSample);

/// Mutable HC projection. The source retains its active evidence but shares
/// the filtered lists. A read index refers to the caller's SAMRecord pool.
pub struct GenotypingLikelihoods<'a> {
    pub alleles: Vec<GlobalRef>,
    pub isNaturalLog: bool,
    pub samples: Vec<GenotypingSample<'a>>,
    variantCallingSubsetUsed: Option<crate::simple_interval::SimpleInterval>,
}

pub struct GenotypingSample<'a> {
    evidence: Vec<usize>,
    source: &'a mut SampleEvidenceLikelihoods,
    values: Vec<Vec<f64>>,
    evidenceIndexBySampleIndex: Option<GlobalRef>,
}

pub fn marginalizeForGenotyping<'a>(
    env: &mut JNIEnv,
    oldAlleles: &[SharedHaplotype],
    source: &'a mut [SampleEvidenceLikelihoods],
    mapper: &AlleleMapper,
    isNaturalLog: bool,
) -> HtsResult<GenotypingLikelihoods<'a>> {
    projectForGenotyping(env, oldAlleles, source.iter_mut(), mapper, isNaturalLog)
}

impl GenotypingSample<'_> {
    pub fn sampleEvidence(&self) -> &[usize] {
        &self.evidence
    }
    pub fn filteredSampleEvidence(&self) -> &[usize] {
        &self.source.filtered
    }
    /// Rows retain their allocated width. Only sampleEvidence().len() columns
    /// are active; the deleted suffix is filled with Java Double.NaN.
    pub fn valuesByAllele(&self) -> &[Vec<f64>] {
        &self.values
    }

    fn removeEvidenceByIndex(&mut self, removed: &[usize]) {
        if removed.is_empty() {
            return;
        }
        let mut kept = Vec::with_capacity(self.evidence.len() - removed.len());
        let mut deleted = 0;
        for (i, &id) in self.evidence.iter().enumerate() {
            if removed.get(deleted) == Some(&i) {
                deleted += 1;
                continue;
            }
            kept.push(id);
            for row in &mut self.values {
                row[i - deleted] = row[i];
            }
        }
        for row in &mut self.values {
            row[kept.len()..].fill(f64::NAN);
        }
        self.evidence = kept;
        self.evidenceIndexBySampleIndex = None;
    }
    /// SAMRecordToGATKReadAdapter delegates equality and hashing to the
    /// encapsulated SAMRecord. Preserve last-index-wins for equal reads.
    pub fn evidenceIndex(
        &mut self,
        env: &mut JNIEnv,
        reads: &[GlobalRef],
        evidence: &JObject,
    ) -> HtsResult<i32> {
        use crate::instance_method::invoke;
        self.fillEvidenceToIndexCache(env, reads)?;
        let index = self
            .evidenceIndexBySampleIndex
            .as_ref()
            .expect("initialized above");
        Ok(invoke!(
            env,
            index.as_obj(),
            "getInt",
            "(Ljava/lang/Object;)I",
            &[evidence.into()]
        )?
        .i()?)
    }
}

impl GenotypingLikelihoods<'_> {
    /// The predicate receives (sample index, evidence ID). Commit the
    /// primary removal before testing the shared filtered list, as in HC.
    pub fn retainEvidence(
        &mut self,
        mut predicate: impl FnMut(usize, usize) -> HtsResult<bool>,
    ) -> HtsResult<()> {
        for (s, sample) in self.samples.iter_mut().enumerate() {
            let mut removed = Vec::new();
            for (i, &id) in sample.evidence.iter().enumerate() {
                if !predicate(s, id)? {
                    removed.push(i);
                }
            }
            sample.removeEvidenceByIndex(&removed);
            let mut filtered = Vec::new();
            for &id in &sample.source.filtered {
                if predicate(s, id)? {
                    filtered.push(id);
                }
            }
            sample.source.filtered = filtered;
        }
        Ok(())
    }
    pub fn setVariantCallingSubsetUsed(&mut self, loc: crate::simple_interval::SimpleInterval) {
        self.variantCallingSubsetUsed = Some(loc);
    }
    pub fn getVariantCallingSubsetApplied(
        &self,
    ) -> Option<&crate::simple_interval::SimpleInterval> {
        self.variantCallingSubsetUsed.as_ref()
    }
}

impl GenotypingSample<'_> {
    fn fillEvidenceToIndexCache(
        &mut self,
        env: &mut JNIEnv,
        reads: &[GlobalRef],
    ) -> HtsResult<()> {
        use crate::instance_method::invoke;
        if self.evidenceIndexBySampleIndex.is_none() {
            let index = env.new_object(
                "it/unimi/dsi/fastutil/objects/Object2IntOpenHashMap",
                "(I)V",
                &[(self.evidence.len() as i32).into()],
            )?;
            let index = env.auto_local(index);
            invoke!(env, &*index, "defaultReturnValue", "(I)V", &[(-1).into()])?;
            for (i, &id) in self.evidence.iter().enumerate() {
                let read = reads
                    .get(id)
                    .ok_or_else(|| Failure(3, format!("Missing SAM record for evidence {id}")))?;
                invoke!(
                    env,
                    &*index,
                    "put",
                    "(Ljava/lang/Object;I)I",
                    &[read.as_obj().into(), (i as i32).into()]
                )?;
            }
            self.evidenceIndexBySampleIndex = Some(env.new_global_ref(&*index)?);
        }
        Ok(())
    }
}

/// One entry of an ordered evidence map. IDs index the same sample's
/// SAMRecord pool as the likelihood columns, extended with filtered reads.
/// Both a null and an empty input list are represented by an empty vector.
pub struct SampleEvidenceBatch<'a> {
    pub name: crate::sample_list::SampleName,
    pub reads: &'a [GlobalRef],
    pub ids: Vec<usize>,
}

impl GenotypingLikelihoods<'_> {
    pub fn addEvidence(
        &mut self,
        env: &mut JNIEnv,
        samples: &dyn crate::sample_list::SampleList,
        evidenceBySample: &[SampleEvidenceBatch],
        initialLikelihood: f64,
    ) -> HtsResult<()> {
        for batch in evidenceBySample {
            let sampleIndex = samples.indexOfSample(Some(&batch.name)).map_err(|err| {
                Failure(3, format!("java.lang.IllegalArgumentException: {err:?}"))
            })?;
            let Some(sample) = self.samples.get_mut(sampleIndex as usize) else {
                let name = String::from_utf16_lossy(&batch.name);
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: input sample {name} is not part of the evidence-likelihoods collection")));
            };
            if batch.ids.is_empty() {
                continue;
            }
            let old = sample.evidence.len();
            sample.appendEvidence(env, batch)?;
            sample.extendsLikelihoodArrays(initialLikelihood, old)?;
        }
        Ok(())
    }
}

impl GenotypingSample<'_> {
    fn appendEvidence(&mut self, env: &mut JNIEnv, batch: &SampleEvidenceBatch) -> HtsResult<()> {
        use crate::instance_method::invoke;
        self.fillEvidenceToIndexCache(env, batch.reads)?;
        let index = self
            .evidenceIndexBySampleIndex
            .as_ref()
            .expect("initialized above")
            .as_obj();
        for &id in &batch.ids {
            let read = batch
                .reads
                .get(id)
                .ok_or_else(|| Failure(3, format!("Missing SAM record for evidence {id}")))?
                .as_obj();
            let previous = invoke!(
                env,
                index,
                "put",
                "(Ljava/lang/Object;I)I",
                &[read.into(), (self.evidence.len() as i32).into()]
            )?
            .i()?;
            if previous == -1 {
                self.evidence.push(id);
            } else {
                invoke!(
                    env,
                    index,
                    "put",
                    "(Ljava/lang/Object;I)I",
                    &[read.into(), previous.into()]
                )?;
            }
        }
        Ok(())
    }
    fn extendsLikelihoodArrays(&mut self, initialLikelihood: f64, old: usize) -> HtsResult<()> {
        let count = self.evidence.len();
        self.ensureLikelihoodsMatrixEvidenceCapacity(count)?;
        for row in &mut self.values {
            row[old..count].fill(initialLikelihood);
        }
        Ok(())
    }
    fn ensureLikelihoodsMatrixEvidenceCapacity(&mut self, count: usize) -> HtsResult<()> {
        // Java tracks the shortest row, not the allocator's spare capacity.
        let current = self.values.iter().map(Vec::len).min().unwrap_or(0);
        if current < count {
            let capacity = (count as i32).wrapping_shl(1);
            if capacity < 0 {
                return Err(Failure(
                    3,
                    format!("java.lang.NegativeArraySizeException: {capacity}"),
                ));
            }
            for row in &mut self.values {
                row.truncate(current);
                row.resize(capacity as usize, f64::NAN);
            }
        }
        Ok(())
    }
}

fn projectForGenotyping<'a>(
    env: &mut JNIEnv,
    oldAlleles: &[SharedHaplotype],
    sources: impl ExactSizeIterator<Item = &'a mut SampleEvidenceLikelihoods>,
    mapper: &AlleleMapper,
    isNaturalLog: bool,
) -> HtsResult<GenotypingLikelihoods<'a>> {
    let groups = newToOldAlleleIndexMap(env, oldAlleles, mapper)?;
    let mut samples = Vec::with_capacity(sources.len());
    for source in sources {
        let values = marginalLikelihoodsDirect(env, source, oldAlleles.len(), &groups)?;
        samples.push(GenotypingSample {
            evidence: source.evidence.clone(),
            values,
            source,
            evidenceIndexBySampleIndex: None,
        });
    }
    Ok(GenotypingLikelihoods {
        alleles: mapper.iter().map(|(a, _)| a.clone()).collect(),
        isNaturalLog,
        samples,
        variantCallingSubsetUsed: None,
    })
}

impl<'a> GenotypingLikelihoods<'a> {
    /// Transfer the borrows of the original haplotype matrix to a fresh
    /// projection. Its active columns have not been contamination-filtered;
    /// each source's filtered list already reflects previous retainEvidence.
    pub(crate) fn remarginalizeForAnnotation(
        self,
        env: &mut JNIEnv,
        oldAlleles: &[SharedHaplotype],
        mapper: &AlleleMapper,
    ) -> HtsResult<Self> {
        let sources = self.samples.into_iter().map(|sample| sample.source);
        projectForGenotyping(env, oldAlleles, sources, mapper, self.isNaturalLog)
    }
}

impl GenotypingSample<'_> {
    fn evidenceByBestAlleleMap(&self, alleleCount: usize) -> Vec<Vec<usize>> {
        let mut groups = vec![Vec::new(); alleleCount];
        let rows: Vec<_> = self
            .values
            .iter()
            .take(alleleCount)
            .map(Vec::as_slice)
            .collect();
        for (column, &read) in self.evidence.iter().enumerate() {
            // This overload has no allele priorities. isInformative always
            // uses the log10 threshold, even on natural-log input.
            let best = searchBestAllele(&rows, column, None, LOG_10_INFORMATIVE_THRESHOLD, None);
            if best.isInformative() {
                if let Some(index) = best.allele {
                    groups[index].push(read);
                }
            }
        }
        groups
    }

    /// None selects the entire list. Even an empty selection populates the
    /// original fastutil cache. Equal read keys resolve to the last index.
    fn removeEvidence(
        &mut self,
        env: &mut JNIEnv,
        reads: &[GlobalRef],
        selection: Option<&[usize]>,
    ) -> HtsResult<()> {
        self.fillEvidenceToIndexCache(env, reads)?;
        let index = self
            .evidenceIndexBySampleIndex
            .as_ref()
            .expect("initialized above")
            .as_obj();
        let ids = selection.unwrap_or(&self.evidence);
        let mut remove = Vec::with_capacity(ids.len());
        for &id in ids {
            let read = reads
                .get(id)
                .ok_or_else(|| Failure(3, format!("Missing SAM record for evidence {id}")))?;
            let found = invoke!(
                env,
                index,
                "getInt",
                "(Ljava/lang/Object;)I",
                &[read.as_obj().into()]
            )?
            .i()?;
            if found == -1 {
                return Err(Failure(
                    3,
                    "java.lang.IllegalArgumentException: evidence provided is not in sample".into(),
                ));
            }
            remove.push(found as usize);
        }
        remove.sort_unstable();
        remove.dedup();
        self.removeEvidenceByIndex(&remove);
        Ok(())
    }
}

impl GenotypingLikelihoods<'_> {
    /// Sample order is significant: every partial removal advances the
    /// caller-wide random data generator before the next sample.
    pub fn contaminationDownsampling(
        &mut self,
        env: &mut JNIEnv,
        samples: &dyn crate::sample_list::SampleList,
        perSampleDownsamplingFraction: &JObject,
        readsBySample: &[&[GlobalRef]],
    ) -> HtsResult<()> {
        if perSampleDownsamplingFraction.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        for (s, sample) in self.samples.iter_mut().enumerate() {
            let sampleName = samples.getSample(s as i32).map_err(|err| {
                Failure(3, format!("java.lang.IllegalArgumentException: {err:?}"))
            })?;
            let fraction = env.with_local_frame(6, |env| -> HtsResult<f64> {
                let chars = env.new_char_array(sampleName.len() as i32)?;
                env.set_char_array_region(&chars, 0, sampleName)?;
                let name = env.new_object("java/lang/String", "([C)V", &[(&chars).into()])?;
                let zero = env
                    .call_static_method(
                        "java/lang/Double",
                        "valueOf",
                        "(D)Ljava/lang/Double;",
                        &[0.0.into()],
                    )?
                    .l()?;
                let value = invoke!(
                    env,
                    perSampleDownsamplingFraction,
                    "getOrDefault",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&name).into(), (&zero).into()]
                )?
                .l()?;
                Ok(invoke!(env, &value, "doubleValue", "()D", &[])?.d()?)
            })?;
            if fraction.is_nan() || fraction <= 0.0 {
                continue;
            }
            let groups = sample.evidenceByBestAlleleMap(self.alleles.len());
            let removed = if fraction >= 1.0 {
                None
            } else {
                Some(
                    crate::allele_biased_downsampling_utils::selectAlleleBiasedEvidence(
                        env,
                        &self.alleles,
                        &groups,
                        fraction,
                    )?,
                )
            };
            let reads = readsBySample
                .get(s)
                .ok_or_else(|| Failure(3, format!("Missing SAM records for sample {s}")))?;
            sample.removeEvidence(env, reads, removed.as_deref())?;
        }
        Ok(())
    }
}

/// The subset carries the original indices and JDK hashes of the retained
/// haplotypes. Rebuild the upstream singleton map's iteration order once.
/// The caller relinquishes the old likelihoods, so each row can be moved.
#[cfg(feature = "jdk-math")]
pub(crate) fn removeAllelesToSubset(
    env: &mut JNIEnv,
    oldAlleles: &[SharedHaplotype],
    source: Vec<SampleEvidenceLikelihoods>,
    subset: &[(usize, i32)],
) -> HtsResult<(Vec<SharedHaplotype>, Vec<SampleEvidenceLikelihoods>)> {
    if subset.iter().any(|&(i, _)| i >= oldAlleles.len()) {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: subsetOfAlleles must be a subset of the present alleles".into(),
        ));
    }
    let order = crate::occurrence_matrix::rowOrder(env, subset)?;
    let alleles = order
        .iter()
        .map(|&i| oldAlleles[i].clone())
        .collect::<Vec<_>>();
    let reference = alleles.iter().position(|h| h.borrow().isReference());
    let mut result = Vec::with_capacity(source.len());
    for mut sample in source {
        if sample.values.len() != oldAlleles.len() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: allele count differs from likelihood matrix"
                    .into(),
            ));
        }
        let values = order.iter().map(|&i| std::mem::take(&mut sample.values[i])).collect();
        result.push(SampleEvidenceLikelihoods::fromEvidence(
            values,
            sample.evidence,
            sample.filtered,
            reference,
        )?);
    }
    Ok((alleles, result))
}
