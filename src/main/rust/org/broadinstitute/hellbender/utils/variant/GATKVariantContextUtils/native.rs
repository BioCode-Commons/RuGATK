//! Native variant and genotype operations from GATK 4.7.0.0 GATKVariantContextUtils.
#![allow(non_snake_case)]

use crate::{
    alignment_utils::{normalizeSlices, AlignmentError},
    failure::{Failure, HtsResult},
    genotype_assignment_method::GenotypeAssignmentMethod,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, GenotypeLikelihoods, GenotypesContext,
    GenotypesContextError, VariantContext, VariantContextBuilder,
};
use std::collections::HashMap;

/// GenotypeMergeType from GATKVariantContextUtils.java.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypeMergeType {
    UNIQUIFY,
    PRIORITIZE,
    UNSORTED,
    REQUIRE_UNIQUE,
}

pub fn mergedSampleName(trackName: &str, sampleName: &str, uniquify: bool) -> String {
    if uniquify {
        format!("{sampleName}.{trackName}")
    } else {
        sampleName.to_owned()
    }
}

const SUM_GL_THRESH_NOCALL: f64 = -0.1;

/// Equivalent to testing the values of createAlleleMapping, without allocating
/// the map. A longer reference contributes a suffix, even for nonminimal sites.
#[cfg(feature = "jvm-free")]
pub(crate) fn isAlleleInList(
    ref1: &Allele, alt1: &Allele, ref2: &Allele, altList: &[Allele],
) -> HtsResult<bool> {
    if ref1 == ref2 {
        return Ok(altList.contains(alt1));
    }
    let extend = |a: &Allele, bases: &[u8]| -> HtsResult<Option<Allele>> {
        if a == &Allele::SPAN_DEL {
            Ok(Some(a.clone()))
        } else if a.isSymbolic() || a.isReference() {
            Ok(None)
        } else {
            Allele::extend(a, bases).map(Some).map_err(|e| Failure(3, e.to_string()))
        }
    };
    match ref1.length().cmp(&ref2.length()) {
        std::cmp::Ordering::Equal => Err(Failure(3, format!(
            "java.lang.IllegalStateException: The provided reference alleles do not appear to represent the same position, {ref1} vs. {ref2}"
        ))),
        std::cmp::Ordering::Greater => {
            let suffix = &ref1.getBases()[ref2.length() as usize..];
            let mut present = false;
            for a in altList {
                present |= extend(a, suffix)?.as_ref() == Some(alt1);
            }
            Ok(present)
        }
        std::cmp::Ordering::Less => {
            let suffix = &ref2.getBases()[ref1.length() as usize..];
            Ok(extend(alt1, suffix)?.is_some_and(|a| altList.contains(&a)))
        }
    }
}

fn isInformative(gls: &[f64]) -> bool {
    // MathUtils.sum(double[]) starts at positive zero and adds in order.
    gls.iter().fold(0.0, |sum, value| sum + value) < SUM_GL_THRESH_NOCALL
}

fn error(e: GenotypesContextError) -> Failure {
    Failure(
        3,
        match e.getMessage() {
            Some(message) => format!("{}: {message}", e.className()),
            None => e.className().to_owned(),
        },
    )
}

#[cfg(feature = "jvm-free")]
#[path = "posterior.rs"]
pub mod posterior;

fn noData(gb: &mut GenotypeBuilder, originalGT: &Genotype) -> bool {
    if originalGT.getGQ() == 0
        && originalGT.getDP() == 0
        && (originalGT.isHomRef() || originalGT.isNoCall())
    {
        gb.alleles(vec![Allele::NO_CALL; originalGT.getPloidy() as usize]);
        gb.noPL().noDP().noAD().noGQ().noAttributes();
        return true;
    }
    false
}

/// Assign calls after subsetAlleles has projected PL and GQ. `best` is the
/// first maximum of the scaled GLs. Return false only when noAD() was called.
/// SAC handling is independent of the result and still runs in the caller.
pub(crate) fn makeGenotypeCall(
    gb: &mut GenotypeBuilder,
    assignmentMethod: GenotypeAssignmentMethod,
    genotypeLikelihoods: Option<&[f64]>,
    best: usize,
    gq: f64,
    allelesToUse: &[Allele],
    originalGT: &Genotype,
) -> HtsResult<bool> {
    use GenotypeAssignmentMethod::{
        BEST_MATCH_TO_ORIGINAL, DO_NOT_ASSIGN_GENOTYPES, PREFER_PLS, SET_TO_NO_CALL,
        SET_TO_NO_CALL_NO_ANNOTATIONS, USE_PLS_TO_ASSIGN, USE_POSTERIORS_ANNOTATION,
    };
    if !matches!(
        assignmentMethod,
        BEST_MATCH_TO_ORIGINAL | DO_NOT_ASSIGN_GENOTYPES | PREFER_PLS | SET_TO_NO_CALL
            | SET_TO_NO_CALL_NO_ANNOTATIONS | USE_PLS_TO_ASSIGN | USE_POSTERIORS_ANNOTATION
    ) {
        return Err(Failure(3, format!(
            "java.lang.UnsupportedOperationException: unsupported native genotype assignment method {assignmentMethod:?}"
        )));
    }
    // Assignment uses the original ploidy, even when the caller used a
    // nonzero default to compute the shape of a ploidy-zero sample's PLs.
    let ploidy = originalGT.getPloidy();
    if assignmentMethod == SET_TO_NO_CALL {
        // The upstream method deliberately bypasses the zero-depth reset
        // in this mode. Preserve projected PL, DP, GQ and allele counts.
        gb.alleles(vec![Allele::NO_CALL; ploidy as usize]);
        return Ok(true);
    }
    // For the supported assignment modes every later branch replaces GT.
    // Only the early return requires materializing this initial no-call.
    if noData(gb, originalGT) { return Ok(false); }

    if matches!(assignmentMethod, DO_NOT_ASSIGN_GENOTYPES | USE_POSTERIORS_ANNOTATION) {
        // Neither mode enters an assignment branch in GATK 4.7.0.0.
        // The copied input GT survives unless the preliminary zero-quality
        // hom-ref or missing-genotype check has already reset it.
        if originalGT.getGQ() == 0 && (originalGT.isHomRef() || originalGT.isNoCall()) {
            gb.alleles(vec![Allele::NO_CALL; ploidy as usize]);
        } else {
            // subsetAlleles starts from an empty builder to avoid copying the
            // PL and AD vectors that it will project itself.
            gb.alleles(originalGT.getAlleles().to_vec());
        }
        return Ok(true);
    }
    if assignmentMethod == SET_TO_NO_CALL_NO_ANNOTATIONS {
        // Except for the no-data case above GATK retains DP.
        gb.alleles(vec![Allele::NO_CALL; ploidy as usize])
            .noGQ().noAD().noPL().noAttributes();
        return Ok(false);
    }
    if assignmentMethod == BEST_MATCH_TO_ORIGINAL {
        if originalGT.hasGQ() && originalGT.getGQ() == 0 {
            let first = match originalGT.getPL() {
                None => 0,
                Some(pl) => *pl.first().ok_or_else(|| Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
                ))?,
            };
            if first == 0 {
                gb.alleles(vec![Allele::NO_CALL; ploidy as usize]);
                return Ok(true);
            }
        }
        gb.alleles(bestMatchToOriginalGT(
            allelesToUse,
            originalGT.getAlleles(),
        )?);
        return Ok(true);
    }

    let Some(gls) =
        genotypeLikelihoods.filter(|gls| assignmentMethod != PREFER_PLS || isInformative(gls))
    else {
        gb.alleles(bestMatchToOriginalGT(
            allelesToUse,
            originalGT.getAlleles(),
        )?);
        return Ok(true);
    };
    if gls.is_empty() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: array may not be empty".into(),
        ));
    }
    let index = i32::try_from(best)
        .map_err(|_| Failure(3, "genotype index exceeds Java int range".into()))?;
    let mut finalAlleles = if ploidy == 2 && allelesToUse.len() == 2 && best < 3 {
        // GenotypeAlleleCounts for two diploid alleles is invariant. Avoid
        // locking and copying the general genotype cache for each sample.
        let (a, b) = [(0, 0), (0, 1), (1, 1)][best];
        vec![allelesToUse[a].clone(), allelesToUse[b].clone()]
    } else {
        let counts = crate::genotypes_cache::get(ploidy, index)
            .map_err(|message| Failure(3, message.into()))?;
        // Expand GenotypeAlleleCounts.asAlleleList directly into the builder's
        // owned vector, retaining Java's distinct validation and indexing errors.
        if counts
            .maximum_allele_index()
            .is_some_and(|i| i as usize > allelesToUse.len())
        {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: the provided alleles to use does not contain an element for the maximum allele".into(),
            ));
        }
        let mut alleles = Vec::with_capacity(ploidy as usize);
        for &(i, copies) in counts.allele_counts() {
            let allele = allelesToUse.get(i as usize).ok_or_else(|| Failure(3, format!(
                "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", allelesToUse.len()
            )))?;
            alleles.extend(std::iter::repeat_n(allele.clone(), copies as usize));
        }
        alleles
    };
    // For a singleton, subsetAlleles retained the old GQ, whereas the call
    // itself uses the likelihood-derived GQ even for this case.
    let gq = if gls.len() == 1 {
        GenotypeLikelihoods::getGQLog10FromLikelihoods(index, Some(gls)).map_err(|e| {
            Failure(
                3,
                match e.getMessage() {
                    Some(message) => format!("{}: {message}", e.className()),
                    None => e.className().to_owned(),
                },
            )
        })?
    } else {
        gq
    };
    if finalAlleles.contains(&Allele::NON_REF_ALLELE) {
        let reference = allelesToUse
            .iter()
            .find(|a| a.isReference())
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?;
        finalAlleles.fill(reference.clone());
        gb.alleles(finalAlleles)
            .PL(vec![0; gls.len()])
            .log10PError(0.0);
    } else {
        if best == 0 && gq > SUM_GL_THRESH_NOCALL {
            finalAlleles.fill(Allele::NO_CALL);
        }
        gb.alleles(finalAlleles);
    }
    if allelesToUse.len() > 1 {
        gb.log10PError(gq);
    }
    Ok(true)
}

fn bestMatchToOriginalGT(allelesToUse: &[Allele], originalGT: &[Allele]) -> HtsResult<Vec<Allele>> {
    let reference = allelesToUse.first().ok_or_else(|| {
        Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        )
    })?;
    Ok(originalGT
        .iter()
        .map(|a| {
            if allelesToUse.contains(a) || a.isNoCall() {
                a.clone()
            } else {
                reference.clone()
            }
        })
        .collect())
}

pub fn determineReferenceAllele(
    vcs: &[VariantContext],
    start: Option<i32>,
) -> HtsResult<Option<&Allele>> {
    determineReferenceAlleleFromIter(vcs, start)
}

/// Callers merging borrowed resource records need not clone the genotypes.
pub(crate) fn determineReferenceAlleleFromIter<'a>(
    vcs: impl IntoIterator<Item = &'a VariantContext>,
    start: Option<i32>,
) -> HtsResult<Option<&'a Allele>> {
    let mut selected: Option<&Allele> = None;
    for vc in vcs {
        if start.is_some_and(|pos| pos != vc.getStart()) {
            continue;
        }
        let allele = vc.getReference();
        match selected {
            Some(old) if old.length() == allele.length() && old != allele => {
                return Err(Failure(3, format!(
                    "java.lang.IllegalStateException: The provided variant file(s) have inconsistent references for the same position(s) at {}:{}, {old} vs. {allele}",
                    vc.getContig(), vc.getStart()
                )));
            }
            Some(old) if old.length() >= allele.length() => (),
            _ => selected = Some(allele),
        }
    }
    Ok(selected)
}

pub fn containsInlineIndel(vc: &VariantContext) -> bool {
    containsInlineIndelForAlleles(vc.getReference(), vc.getAlternateAlleles())
}

pub fn containsInlineIndelForAlleles(reference: &Allele, alternates: &[Allele]) -> bool {
    let refLength = reference.length();
    // HTSJDK's allele factory canonicalizes '*' to SPAN_DEL. The Rust
    // representation is a value, so use the corresponding named constant.
    alternates.iter().any(|alt| {
        !alt.isSymbolic() && alt != &Allele::SPAN_DEL && alt.length() != refLength
    })
}

pub(crate) fn isSpanningDeletion(alt: &Allele) -> bool {
    // GATKVCFConstants.isSpanningDeletion accepts both spellings. ALT
    // alleles are non-reference, so the old symbolic form compares by bytes.
    alt == &Allele::SPAN_DEL || alt.getDisplayBases() == b"<*:DEL>"
}

pub fn isSpanningDeletionOnly(vc: &VariantContext) -> bool {
    matches!(vc.getAlternateAlleles(), [alt] if isSpanningDeletion(alt))
}

pub fn isProperlyPolymorphic(vc: &VariantContext) -> HtsResult<bool> {
    let alts = vc.getAlternateAlleles();
    let Some(first) = alts.first() else {
        return Ok(false);
    };
    let spanning = isSpanningDeletion(first);
    if vc.isBiallelic() {
        return Ok(!(spanning || vc.isSymbolic()));
    }
    // Java only inspects the first two ALTs, even if more follow.
    Ok(!(spanning && alts[1] == Allele::NON_REF_ALLELE))
}

/// Return reference calls in the original genotype iteration order.
/// `None` means Java returned the original empty context. Leave the VC's
/// genotypes untouched in that case, including any pending lazy decoder.
pub fn subsetToRefOnly(
    vc: &VariantContext,
    defaultPloidy: i32,
) -> HtsResult<Option<GenotypesContext>> {
    if defaultPloidy < 1 {
        return Err(Failure(
            3,
            format!(
            "java.lang.IllegalArgumentException: defaultPloidy must be >= 1 but got {defaultPloidy}"
        ),
        ));
    }
    let oldGTs = vc.getGenotypes();
    if oldGTs.isEmpty() {
        return Ok(None);
    }
    let mut newGTs = GenotypesContext::withCapacity(oldGTs.size()).map_err(error)?;
    let reference = vc.getReference();
    let mut diploid = GenotypeBuilder::new();
    diploid.alleles([reference.clone(), reference.clone()]);
    for g in oldGTs.iterator().map_err(error)? {
        let gPloidy = match g.getPloidy() {
            0 => defaultPloidy,
            p => p,
        };
        let mut other;
        let gb = if gPloidy == 2 {
            &mut diploid
        } else {
            other = GenotypeBuilder::new();
            other.alleles(vec![reference.clone(); gPloidy as usize])
        };
        // make() shares the immutable allele list. Overwrite all three
        // per-sample fields, including the builder's absent DP/GQ value (-1).
        gb.nameOptional(g.getSampleName())
            .DP(g.getDP())
            .GQ(g.getGQ());
        newGTs.add(gb.make()).map_err(error)?;
    }
    Ok(Some(newGTs))
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantAttribute,VariantAttributes},vcf::{VCFHeader,VCFHeaderLineCount},
};
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
use crate::gatk_vcf_constants::{AS_FILTER_STATUS_KEY,AS_SB_TABLE_KEY,SITE_LEVEL_FILTERS};

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
fn splitAttributesIntoPerAlleleLists(
    vc:&VariantContext,skip:&[&str],outputHeader:&VCFHeader
)->HtsResult<Vec<VariantAttributes>> {
    use crate::gatk_vcf_constants::REPEATS_PER_ALLELE_KEY;
    let mut results=vec![VariantAttributes::new();vc.getAlternateAlleles().len()];
    for (key,value) in vc.getAttributes() {
        if skip.contains(&key.as_str()){continue}
        let line=outputHeader.getInfoHeaderLine(key).ok_or_else(||Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" because \"header\" is null".into()))?;
        let count=if key==REPEATS_PER_ALLELE_KEY {VCFHeaderLineCount::R} else {line.getCountType()};
        match count {
            VCFHeaderLineCount::A|VCFHeaderLineCount::R=>{
                let attr=vc.getAttributeAsList(key);
                let r=count==VCFHeaderLineCount::R;
                if attr.len()!=results.len()+usize::from(r) {
                    return Err(Failure(3,format!("java.lang.IllegalArgumentException: Incorrect attribute size for {key}")));
                }
                for (i,map) in results.iter_mut().enumerate() {
                    let selected=if r {VariantAttribute::List(vec![attr[0].clone(),attr[i+1].clone()])}
                                 else {attr[i].clone()};
                    map.insert(key.clone(),selected);
                }
            },
            _=>for map in &mut results {map.insert(key.clone(),value.clone());},
        }
    }
    Ok(results)
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
fn storeASValue(
    maps:&mut [VariantAttributes],i:usize,key:&str,value:String
)->HtsResult<()> {
    let size=maps.len();
    let map=maps.get_mut(i).ok_or_else(||Failure(3,format!(
        "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {size}"
    )))?;
    map.insert(key.to_owned(),VariantAttribute::String(value));
    Ok(())
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
fn splitASSBTable(vc:&VariantContext,maps:&mut [VariantAttributes])->HtsResult<()> {
    use crate::strand_bias_utils_native::{encode,getSBsForAlleles};
    let pairs=getSBsForAlleles(vc)?;
    // IndexRange(1, 0) is an error in GATK when no strand table is present.
    crate::index_range::IndexRange::new(1,pairs.len() as i32).map_err(|s|Failure(3,s))?;
    let reference=encode(&pairs[0]);
    for (i,alt) in pairs.iter().skip(1).enumerate() {
        storeASValue(maps,i,AS_SB_TABLE_KEY,format!("{reference}|{}",encode(alt)))?;
    }
    Ok(())
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
fn splitASFilters(vc:&VariantContext,maps:&mut [VariantAttributes])->HtsResult<()> {
    let raw=vc.getAttributeAsStringList(AS_FILTER_STATUS_KEY,SITE_LEVEL_FILTERS)
        .into_iter().map(|v|v.unwrap_or_else(||"null".into())).collect::<Vec<_>>().join(",");
    for (i,value) in crate::annotation_utils_native::decodeAnyASListWithRawDelim(&raw).into_iter().enumerate() {
        storeASValue(maps,i,AS_FILTER_STATUS_KEY,value)?;
    }
    Ok(())
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub fn splitSomaticVariantContextToBiallelics(
    vc:VariantContext,trimLeft:bool,outputHeader:&VCFHeader
)->HtsResult<Vec<VariantContext>> {
    use crate::{allele_subsetting_utils::native::subsetSomaticAlleles,variant_walker_base_native::internal};
    if !vc.isVariant() || vc.isBiallelic() {return Ok(vec![vc])}
    let mut attributes=splitAttributesIntoPerAlleleLists(&vc,&[AS_FILTER_STATUS_KEY,AS_SB_TABLE_KEY],outputHeader)?;
    splitASSBTable(&vc,&mut attributes)?;
    splitASFilters(&vc,&mut attributes)?;
    let mut biallelics=Vec::with_capacity(attributes.len());
    for (i,(alt,attrs)) in vc.getAlternateAlleles().iter().zip(attributes).enumerate() {
        let mut builder=VariantContextBuilder::fromVariant(&vc);
        let keep=[vc.getReference().clone(),alt.clone()];
        builder.alleles(keep.to_vec()).attributes(&attrs);
        if let Some(VariantAttribute::String(filters))=attrs.get(AS_FILTER_STATUS_KEY) {
            if !matches!(filters.as_str(),""|"."|"PASS"|SITE_LEVEL_FILTERS) {
                for filter in crate::annotation_utils_native::decodeAnyASList(filters) {
                    builder.filter(filter.as_str()).map_err(internal)?;
                }
            }
        }
        let indices=[0,i as i32+1];
        builder.genotypes(subsetSomaticAlleles(outputHeader,vc.getGenotypes(),&keep,&indices)?);
        biallelics.push(trimAlleles(builder.makeOwned().map_err(internal)?,trimLeft,true)?);
    }
    Ok(biallelics)
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub fn splitVariantContextToBiallelics(
    vc: VariantContext,
    trimLeft: bool,
    genotypeAssignmentMethod: GenotypeAssignmentMethod,
    keepOriginalChrCounts: bool,
) -> HtsResult<Vec<VariantContext>> {
    use crate::allele_subsetting_utils::native::{addInfoFieldAnnotations, subsetAlleles};
    use crate::variant_walker_base_native::internal;
    use GenotypeAssignmentMethod::{SET_TO_NO_CALL, SET_TO_NO_CALL_NO_ANNOTATIONS};
    if !vc.isVariant() {
        return Ok(Vec::new());
    }
    if vc.isBiallelic() {
        return Ok(vec![vc]);
    }
    let original = vc.getGenotypes();
    let assignment = if original.iterator().map_err(error)?.any(|gt| gt.isHetNonRef()) {
        SET_TO_NO_CALL_NO_ANNOTATIONS
    } else {
        genotypeAssignmentMethod
    };
    let mut biallelics = Vec::with_capacity(vc.getAlternateAlleles().len());
    for (index, alt) in vc.getAlternateAlleles().iter().enumerate() {
        let mut builder = VariantContextBuilder::fromVariant(&vc);
        let alleles = [vc.getReference().clone(), alt.clone()];
        builder.alleles(alleles.to_vec());
        for key in vc.getAttributes().keys() {
            if assignment == SET_TO_NO_CALL_NO_ANNOTATIONS
                || !matches!(key.as_str(), "AC" | "AF" | "AN")
            {
                builder.rmAttribute(key);
            }
        }
        if !matches!(assignment, SET_TO_NO_CALL_NO_ANNOTATIONS | SET_TO_NO_CALL) {
            addInfoFieldAnnotations(&vc, &mut builder, index, keepOriginalChrCounts)?;
        }
        builder.genotypes(subsetAlleles(original, 2, vc.getAlleles(), &alleles, assignment)?);
        biallelics.push(trimAlleles(builder.makeOwned().map_err(internal)?, trimLeft, true)?);
    }
    Ok(biallelics)
}

pub fn reverseTrimAlleles(inputVC: VariantContext) -> HtsResult<VariantContext> {
    trimAlleles(inputVC, false, true)
}

fn alignmentError(e:AlignmentError) -> Failure {
    let class = match &e {
        AlignmentError::IllegalArgument(_) => "java.lang.IllegalArgumentException",
        AlignmentError::ArrayIndexOutOfBounds(_) => "java.lang.ArrayIndexOutOfBoundsException",
        AlignmentError::NegativeArraySize(_) => "java.lang.NegativeArraySizeException",
        AlignmentError::OutOfMemory => "java.lang.OutOfMemoryError",
    };
    Failure(3, format!("{class}: {e}"))
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub fn leftAlignAndTrim(vc:VariantContext,reference:&mut crate::reference_context_native::ReferenceContext,
                        maxLeadingBases:i32,trim:bool) -> HtsResult<VariantContext> {
    use rupicard_jdk::java::{lang::object::{JavaEq,JavaHash},util::hash_map::HashMap as JavaMap};
    use crate::variant_walker_base_native::internal;
    if !vc.isIndel() || maxLeadingBases<=0 {return Ok(vc);}
    struct Key<'a>(&'a Allele);
    impl JavaHash for Key<'_> {fn java_hash(&self)->i32{self.0.hashCode()}}
    impl JavaEq for Key<'_> {fn java_equals(&self,other:&Self)->bool{self.0==other.0}}

    let alleles=vc.getAlleles();
    let mut leading=maxLeadingBases.min(10);
    loop {
        let refStart=vc.getStart().wrapping_sub(leading).max(1);
        let offset=vc.getStart().wrapping_sub(refStart);
        let bases=reference.getBases(vc.getContig(),refStart,vc.getEnd())?;
        let prefix=bases.get(..offset as usize).ok_or_else(||internal("Reference does not cover the variant start"))?;
        let mut sequences=Vec::with_capacity(alleles.len());
        let mut ranges=Vec::with_capacity(alleles.len());
        for a in alleles {
            let mut sequence=Vec::with_capacity(prefix.len()+a.getBases().len());
            sequence.extend_from_slice(prefix);
            sequence.extend_from_slice(a.getBases());
            sequences.push(sequence);
            ranges.push((offset+1)..(offset+a.length()));
        }
        let (left,right)=normalizeSlices(&sequences,&mut ranges,offset,trim).map_err(alignmentError)?;
        if (left,right)==(0,0){return Ok(vc);}
        if left==offset && leading<maxLeadingBases {
            leading=leading.saturating_mul(2).min(maxLeadingBases);
            continue;
        }
        // Collectors.toMap uses the original alleles as keys. HTSJDK
        // moves the reference first but retains the HashMap order of ALTs.
        let mut mapping=JavaMap::new();
        let mut replacements=Vec::with_capacity(alleles.len());
        for (i,a) in alleles.iter().enumerate() {
            let begin=(offset-left) as usize;
            let end=(offset-right+a.length()) as usize;
            let slice=sequences[i].get(begin..end).ok_or_else(||internal("Allele normalization outside the reference window"))?;
            replacements.push(Allele::create(slice,i==0)
                .map_err(|e|Failure(3,format!("{}: {}",e.className(),e.getMessage())))?);
            mapping.put(Key(a),i).map_err(|_|Failure(69,"Treeified allele maps are not supported.".into()))?;
        }
        let mut genotypes=GenotypesContext::withCapacity(vc.getNSamples()).map_err(error)?;
        for genotype in vc.getGenotypes().iterator().map_err(error)? {
            let calls=genotype.getAlleles().iter().map(|call| {
                alleles.iter().position(|a|a==call).map_or(Allele::NO_CALL,|i|replacements[i].clone())
            }).collect::<Vec<_>>();
            let gt=GenotypeBuilder::fromGenotype(genotype).alleles(calls).make();
            genotypes.add(gt).map_err(error)?;
        }
        let updated=mapping.values().map_err(|_|internal("Missing allele iteration order"))?
            .map(|&i|replacements[i].clone()).collect::<Vec<_>>();
        let mut builder=VariantContextBuilder::fromVariant(&vc);
        builder.start(i64::from(vc.getStart().wrapping_sub(left)))
            .stop(i64::from(vc.getEnd().wrapping_sub(right))).alleles(updated).genotypes(genotypes);
        return builder.makeOwned().map_err(|e|Failure(3,match e.getMessage(){
            Some(message)=>format!("{}: {message}",e.className()),None=>e.className().to_owned()
        }));
    }
}

pub fn trimAlleles(
    inputVC: VariantContext,
    trimForward: bool,
    trimReverse: bool,
) -> HtsResult<VariantContext> {
    let original = inputVC.getAlleles();
    if original.len() <= 1
        || original
            .iter()
            .any(|a| a.length() == 1 && a != &Allele::SPAN_DEL)
    {
        return Ok(inputVC);
    }

    // The two directions interact during normalization. Only apply the
    // requested directions after restoring the anchor of an empty range.
    let mut sequences = Vec::with_capacity(original.len());
    let mut ranges = Vec::with_capacity(original.len());
    for a in original {
        if !a.isSymbolic() && a != &Allele::SPAN_DEL {
            sequences.push(a.getBases());
            ranges.push(0..a.length());
        }
    }
    let (left, endTrim) = normalizeSlices(&sequences, &mut ranges, 0, true).map_err(alignmentError)?;
    let startTrim = -left;
    let emptyAllele = ranges.iter().any(|r| r.is_empty());
    let front = if trimForward {
        startTrim - i32::from(emptyAllele && startTrim > 0)
    } else {
        0
    };
    let back = if trimReverse {
        endTrim - i32::from(emptyAllele && startTrim == 0)
    } else {
        0
    };
    if front == 0 && back == 0 {
        return Ok(inputVC);
    }

    let mut alleles = Vec::with_capacity(original.len());
    for a in original {
        if a.isSymbolic() || a == &Allele::SPAN_DEL {
            alleles.push(a.clone());
        } else {
            // Every concrete site allele is nonempty. The restored anchor
            // ensures that at least one base survives in each such allele.
            let bases = &a.getBases()[front as usize..(a.length() - back) as usize];
            alleles.push(
                Allele::create(bases, a.isReference())
                    .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?,
            );
        }
    }
    let genotypes = updateGenotypesWithMappedAlleles(inputVC.getGenotypes(), original, &alleles)?;
    // Both coordinate expressions use Java int arithmetic before widening.
    let start = inputVC.getStart().wrapping_add(front);
    let stop = start.wrapping_add(alleles[0].length()).wrapping_sub(1);
    let mut builder = VariantContextBuilder::fromVariant(&inputVC);
    builder
        .start(i64::from(start))
        .stop(i64::from(stop))
        .alleles(alleles)
        .genotypes(genotypes);
    builder.makeOwned().map_err(|e| {
        Failure(
            3,
            match e.getMessage() {
                Some(message) => format!("{}: {message}", e.className()),
                None => e.className().to_owned(),
            },
        )
    })
}

fn updateGenotypesWithMappedAlleles(
    originalGenotypes: &GenotypesContext,
    original: &[Allele],
    trimmed: &[Allele],
) -> HtsResult<GenotypesContext> {
    let alleleMapper: HashMap<_, _> = original.iter().zip(trimmed).collect();
    let mut updated = GenotypesContext::withCapacity(originalGenotypes.size()).map_err(error)?;
    for genotype in originalGenotypes.iterator().map_err(error)? {
        // AlleleMapper.remap retains no-calls and any other unmapped allele.
        let calls = genotype
            .getAlleles()
            .iter()
            .map(|a| alleleMapper.get(a).copied().unwrap_or(a).clone())
            .collect::<Vec<_>>();
        let g = GenotypeBuilder::fromGenotype(genotype)
            .alleles(calls)
            .make();
        updated.add(g).map_err(error)?;
    }
    Ok(updated)
}

pub(crate) fn isTandemRepeat(
    vc: &VariantContext,
    refBasesStartingAtVCWithPad: &[u8],
) -> HtsResult<bool> {
    if !vc.isIndel() {
        return Ok(false);
    }
    let bases = refBasesStartingAtVCWithPad
        .get(1..)
        .ok_or("Missing indel anchor base")?;
    for alt in vc.getAlternateAlleles() {
        if !isRepeatAllele(vc.getReference(), alt, bases)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn isRepeatAllele(reference: &Allele, alt: &Allele, bases: &[u8]) -> HtsResult<bool> {
    if !Allele::oneIsPrefixOfOther(reference, alt).map_err(|e| Failure(2, e.to_string()))? {
        return Ok(false);
    }
    if reference.length() > alt.length() {
        Ok(basesAreRepeated(
            reference.getBases(),
            alt.getBases(),
            bases,
            2,
        ))
    } else {
        Ok(basesAreRepeated(
            alt.getBases(),
            reference.getBases(),
            bases,
            1,
        ))
    }
}

fn basesAreRepeated(
    long: &[u8],
    short: &[u8],
    reference: &[u8],
    minNumberOfMatches: usize,
) -> bool {
    let Some(unit) = long.get(short.len()..) else {
        return false;
    };
    (0..minNumberOfMatches)
        .all(|i| reference.get(i * unit.len()..(i + 1) * unit.len()) == Some(unit))
}

/// The no-call option can cause AC, AN and AF to be recomputed.
#[cfg(feature = "jvm-free")]
pub(crate) fn addChromosomeCountsToHeader(
    lines: &mut Vec<ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine>,
) -> HtsResult<()> {
    use ruhtsjdk::htsjdk::variant::vcf::VCFStandardHeaderLines;
    for id in ["AC", "AN", "AF"] {
        lines.push(VCFStandardHeaderLines::getInfoLine(id)
            .map_err(crate::variant_walker_base_native::internal)?.clone().into());
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn setFilteredGenotypeToNocall(
    builder: &mut VariantContextBuilder,
    vc: &VariantContext,
    setFilteredGenotypesToNocall: bool,
    filters: impl FnMut(&VariantContext, &Genotype) -> HtsResult<Vec<String>>,
) -> HtsResult<()> {
    use crate::variant_walker_base_native::internal;
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContextUtils;
    let (genotypes, haveFilteredNoCallAlleles) =
        applyGenotypeFilters(vc, setFilteredGenotypesToNocall, filters)?;
    builder.genotypes(genotypes);
    if haveFilteredNoCallAlleles {
        let input = vc.getGenotypes().getGenotypes().map_err(internal)?;
        let founders: std::collections::HashSet<String> = input.iter().filter_map(|g| g.getSampleName().map(str::to_owned)).collect();
        VariantContextUtils::calculateChromosomeCountsForBuilderWithFounders(
            builder, true, &founders,
        ).map_err(internal)?;
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn applyGenotypeFilters(
    vc: &VariantContext,
    setFilteredGenotypesToNocall: bool,
    mut filters: impl FnMut(&VariantContext, &Genotype) -> HtsResult<Vec<String>>,
) -> HtsResult<(GenotypesContext, bool)> {
    use crate::variant_walker_base_native::internal;
    let input = vc.getGenotypes().getGenotypes().map_err(internal)?;
    let mut genotypes = Vec::with_capacity(input.len());
    let mut haveFilteredNoCallAlleles = false;
    for g in input {
        if g.isCalled() {
            let names = filters(vc, g)?;
            if names.is_empty() && !g.isFiltered() {
                // The reader already materialized this immutable genotype
                // with the same alleles and no FT. No builder edit remains.
                genotypes.push(g.clone());
                continue;
            }
            let mut gb = GenotypeBuilder::fromGenotype(g);
            if setFilteredGenotypesToNocall && !names.is_empty() {
                haveFilteredNoCallAlleles = true;
                gb.alleles(vec![Allele::NO_CALL; g.getPloidy() as usize]);
            }
            genotypes.push(gb.filters(names).make().into());
        } else {
            genotypes.push(g.clone());
        }
    }
    Ok((GenotypesContext::fromGenotypes(genotypes), haveFilteredNoCallAlleles))
}

/// Pairwise allele operations for variant-driven pileups, including the
/// three-valued comparison when a read ends inside a multi-base allele.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) mod pileup {
    use super::{Allele, HtsResult};
    use crate::{queryname_sam::exception, read_pileup::variant::Element, trilean::Trilean};
    #[derive(Copy, Clone, PartialEq, Eq)]
    pub(crate) enum Type {
        NoVariation,
        Symbolic,
        Snp,
        Mnp,
        Indel,
    }

    pub(crate) fn typeOfVariant(reference: &Allele, allele: &Allele) -> HtsResult<Type> {
        if reference.isSymbolic() {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Unexpected error: encountered a record with a symbolic reference allele",
            ));
        }
        if allele.isSymbolic() {
            return Ok(Type::Symbolic);
        }
        if allele == &Allele::SPAN_DEL {
            return Ok(Type::NoVariation);
        }
        if reference == &Allele::SPAN_DEL {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Unexpected error: encountered a record with a spanning deletion reference allele",
            ));
        }
        if reference.length() != allele.length() {
            return Ok(Type::Indel);
        }
        if reference.basesMatchAllele(allele) {
            return Ok(Type::NoVariation);
        }
        let differences = reference
            .getBases()
            .iter()
            .zip(allele.getBases())
            .filter(|(a, b)| a != b)
            .take(2)
            .count();
        Ok(if allele.length() == 1 || differences == 1 {
            Type::Snp
        } else {
            Type::Mnp
        })
    }

    pub(crate) fn isComplexIndel(reference: &Allele, alt: &Allele) -> bool {
        let (r, a) = (reference.getBases(), alt.getBases());
        !reference.isSymbolic()
            && !alt.isSymbolic()
            && r.len() != a.len()
            && r.len().min(a.len()) > 1
            && !r.starts_with(a)
            && !a.starts_with(r)
    }

    pub(crate) fn doesReadContainAllele(pe: &Element<'_>, allele: &Allele) -> Trilean {
        pe.bases
            .get(pe.offset..pe.offset + allele.getBases().len())
            .map_or(Trilean::UNKNOWN, |s| Trilean::of(allele.basesMatch(s)))
    }

    fn isIndelInThePileupElement(
        pe: &Element<'_>,
        reference: &Allele,
        alt: &Allele,
    ) -> HtsResult<bool> {
        if pe.beforeInsertion {
            // getNextIndelCigarElement prefers D when I and D coincide.
            if pe.beforeDeletion {
                return Ok(false);
            }
            let first = pe.offset + 1;
            let Some(bases) = pe.bases.get(first..first + pe.indelLength) else {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Unexpected base in insertion allele",
                ));
            };
            return Ok(Allele::extend(reference, bases)
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?
                .basesMatchAllele(alt));
        }
        Ok(pe.beforeDeletion && reference.length() - alt.length() == pe.indelLength as i32)
    }

    pub(crate) fn chooseAlleleForRead<'a>(
        pe: &Element<'_>,
        reference: &'a Allele,
        alts: &'a [Allele],
        minBQ: i32,
    ) -> HtsResult<Option<&'a Allele>> {
        let mut chosen = None;
        if doesReadContainAllele(pe, reference) == Trilean::TRUE
            && !pe.beforeDeletion
            && !pe.beforeInsertion
        {
            chosen = Some(reference);
        } else {
            // Do not break after a match: the last compatible alternate wins.
            for alt in alts {
                if match typeOfVariant(reference, alt)? {
                    Type::Indel => isIndelInThePileupElement(pe, reference, alt)?,
                    Type::Mnp | Type::Snp => doesReadContainAllele(pe, alt) == Trilean::TRUE,
                    _ => false,
                } {
                    chosen = Some(alt);
                }
            }
        }
        Ok(chosen.filter(|a| {
            let end = (pe.offset + a.getBases().len()).min(pe.qualities.len());
            pe.qualities
                .get(pe.offset..end)
                .and_then(|q| q.iter().min())
                .map_or(-1, |q| i32::from(*q))
                >= minBQ
        }))
    }
}

/// The single-alternate form of createAlleleMapping. A mapped '*' never
/// receives the padding suffix, and absent symbolic keys have no entry.
#[cfg(feature = "jvm-free")]
pub(crate) fn createAlleleMapping<'a>(
    reference: &Allele,
    inputRef: &Allele,
    alt: &'a Allele,
) -> HtsResult<Option<std::borrow::Cow<'a, Allele>>> {
    use std::borrow::Cow;
    if reference.length() < inputRef.length() {
        return Err(Failure(3,format!("java.lang.IllegalStateException: BUG: inputRef={inputRef} is longer than refAllele={reference}")));
    }
    if reference.length() == inputRef.length() || alt == &Allele::SPAN_DEL {
        return Ok(Some(Cow::Borrowed(alt)));
    }
    if alt.isSymbolic() || alt.isReference() {
        return Ok(None);
    }
    let suffix = &reference.getBases()[inputRef.length() as usize..];
    Allele::extend(alt, suffix)
        .map(|a| Some(Cow::Owned(a)))
        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))
}

/// The assembly caller creates the records itself and each HC source
/// occupies a contiguous run. The records have no genotypes, IDs, quality
/// or filters. This is not the general VCF merge entry point.
#[cfg(feature = "jvm-free")]
pub(crate) fn simpleMerge(vcs: &[VariantContext]) -> HtsResult<Option<VariantContext>> {
    use ruhtsjdk::htsjdk::variant::variantcontext::{
        VariantAttribute, VariantAttributes, VariantContextError,
    };
    use std::collections::HashSet;
    let Some(first) = vcs.first() else {
        return Ok(None);
    };
    let Some(reference) = determineReferenceAllele(vcs, None)? else {
        return Ok(None);
    };
    let mut longest = first;
    let mut alleles = Vec::with_capacity(vcs.len() + 1);
    let mut attributes = VariantAttributes::new();
    let mut inconsistent = HashSet::new();
    let mut depth = 0i32;
    let failure = |e: VariantContextError| {
        Failure(
            3,
            match e.getMessage() {
                Some(msg) => format!("{}: {msg}", e.className()),
                None => e.className().into(),
            },
        )
    };
    for vc in vcs {
        if vc.getStart() != first.getStart() {
            let first = first.toString().map_err(failure)?;
            let second = vc.toString().map_err(failure)?;
            return Err(Failure(3,format!("java.lang.IllegalStateException: BUG: attempting to merge VariantContexts with different start sites: first={first} second={second}")));
        }
        if vc.getEnd() > longest.getEnd() {
            longest = vc;
        }
        // resolveIncompatibleAlleles returns the original list for equal
        // references, but inserts a remapped reference after all alternates.
        if vc.getReference() == reference {
            for allele in vc.getAlleles() {
                if !alleles.contains(allele) {
                    alleles.push(allele.clone());
                }
            }
        } else {
            for alt in vc.getAlternateAlleles() {
                if let Some(mapped) = createAlleleMapping(reference, vc.getReference(), alt)? {
                    if !alleles.contains(mapped.as_ref()) {
                        alleles.push(mapped.into_owned());
                    }
                }
            }
            if !alleles.contains(reference) {
                alleles.push(reference.clone());
            }
        }
        if vc.hasAttribute("DP") {
            let dp = vc
                .getAttributeAsInt("DP", 0)
                .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
            depth = depth.wrapping_add(dp);
        }
        for (key, value) in vc.getAttributes() {
            if inconsistent.contains(key.as_str()) {
                continue;
            }
            if let Some(old) = attributes.get(key) {
                if !matches!(old,VariantAttribute::String(s) if s==".") {
                    if old != value {
                        inconsistent.insert(key.as_str());
                        attributes.remove(key);
                    }
                    continue;
                }
            }
            attributes.insert(key.clone(), value.clone());
        }
    }
    if !attributes.is_empty()
        && vcs
            .iter()
            .any(|v| v.getAlleles().len() != 1 && v.getAlleles() != alleles.as_slice())
    {
        // calculateChromosomeCounts(...,true) for an ungenotyped event.
        for key in ["AN", "AC", "AF"] {
            attributes.remove(key);
        }
    }
    if depth > 0 {
        attributes.insert("DP".to_owned(), VariantAttribute::String(depth.to_string()));
    }
    let mut builder = VariantContextBuilder::withLocation(
        first.getSource().unwrap_or_default(),
        longest.getContig(),
        i64::from(longest.getStart()),
        i64::from(longest.getEnd()),
        alleles,
    );
    if !attributes.is_empty() {
        builder.attributes(&attributes);
    }
    builder.makeOwned().map(Some).map_err(failure)
}

#[path = "gq.rs"]
mod gq;
pub use gq::calculateGQFromPLs;

/// Rightmost call overlapping one locus. Equal starts retain input order.
#[cfg(feature = "jvm-free")]
pub fn getOverlappingVariantContext<'v>(
    contig: &str,
    position: i32,
    maybeOverlapping: &'v [VariantContext],
) -> Option<&'v VariantContext> {
    let mut overlaps: Option<&VariantContext> = None;
    for vc in maybeOverlapping {
        if vc.getContig() == contig
            && vc.getStart() <= position
            && vc.getEnd() >= position
            && overlaps.is_none_or(|old| vc.getStart() > old.getStart())
        {
            overlaps = Some(vc);
        }
    }
    overlaps
}

/// Index the first allele list in the second after extending shorter REF
/// representations. createAlleleMapping omits the REF entry and any symbolic
/// ALT that cannot be extended. Java therefore uses a null key in both cases.
#[cfg(feature = "jvm-free")]
pub fn alleleIndices(alleles1: &[Allele], alleles2: &[Allele]) -> HtsResult<Vec<Option<usize>>> {
    use crate::{copy_number_argument_validation_utils::illegalArgument, queryname_sam::exception};
    use std::borrow::Cow;

    let (Some(ref1), Some(ref2)) = (alleles1.first(), alleles2.first()) else {
        return Err(illegalArgument(
            "alleles lists must at least contain a reference allele.",
        ));
    };
    if !ref1.isReference() || !ref2.isReference() {
        return Err(illegalArgument(
            "First allele in each list must be reference.",
        ));
    }
    let commonRef=match ref1.length().cmp(&ref2.length()){
   std::cmp::Ordering::Less=>ref2,
   std::cmp::Ordering::Equal if ref1!=ref2=>return Err(exception(
      "java.lang.IllegalStateException",
      format!("The provided reference alleles do not appear to represent the same position, {ref1} vs. {ref2}"),
   )),
   _=>ref1,
 };
    fn createAlleleMapping<'a>(
        common: &Allele,
        input: &'a [Allele],
    ) -> HtsResult<Vec<Option<Cow<'a, Allele>>>> {
        let mut result = Vec::with_capacity(input.len());
        result.push(None);
        let suffix = &common.getBases()[input[0].length() as usize..];
        for a in &input[1..] {
            result.push(if suffix.is_empty() || a == &Allele::SPAN_DEL {
                Some(Cow::Borrowed(a))
            } else if a.isSymbolic() || a.isReference() {
                None
            } else {
                Some(Cow::Owned(
                    Allele::extend(a, suffix).map_err(|e| Failure(3, e.to_string()))?,
                ))
            });
        }
        Ok(result)
    }
    let left = createAlleleMapping(commonRef, alleles1)?;
    let right = createAlleleMapping(commonRef, alleles2)?;
    let mut commonToIndex2 = HashMap::with_capacity(right.len());
    for (n, a) in right.iter().enumerate() {
        if let Some(previous) = commonToIndex2.insert(a.as_deref(), n) {
            let name = a
                .as_deref()
                .map(ToString::to_string)
                .unwrap_or_else(|| "null".to_string());
            return Err(exception(
                "java.lang.IllegalStateException",
                format!("Duplicate key {name} (attempted merging values {previous} and {n})"),
            ));
        }
    }
    Ok(left
        .iter()
        .map(|a| commonToIndex2.get(&a.as_deref()).copied())
        .collect())
}

/// GATK's biallelic splitter returns a singleton containing the original
/// record. Keep that path borrowed to avoid touching lazy genotypes.
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub fn splitVariantContextToEvents(
    vc: &VariantContext,
    trimLeft: bool,
    genotypeAssignmentMethod: GenotypeAssignmentMethod,
    keepOriginalChrCounts: bool,
) -> HtsResult<Vec<crate::haplotype_event_native::Event>> {
    use crate::haplotype_event_native::Event;
    if !vc.isVariant() {
        return Ok(Vec::new());
    }
    if vc.isBiallelic() {
        return Ok(vec![Event::ofWithoutAttributes(vc)?]);
    }
    splitVariantContextToBiallelics(
        vc.clone(), trimLeft, genotypeAssignmentMethod, keepOriginalChrCounts,
    )?.iter().map(Event::ofWithoutAttributes).collect()
}

/// Create the writer for a resolved output path. The caller supplies its
/// logger so the unrecognized-extension warning respects the current level.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn createVCFWriter(
    outPath: &std::path::Path,
    referenceDictionary: Option<ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>,
    createMD5: bool,
    options: impl IntoIterator<Item = ruhtsjdk::htsjdk::variant::variantcontext::writer::Options>,
    warn: impl FnOnce(&str),
) -> HtsResult<Box<dyn ruhtsjdk::htsjdk::variant::variantcontext::writer::VariantContextWriter>> {
    createVCFWriterWithClosePolicy(outPath, referenceDictionary, createMD5, options, warn, false)
}

/// If the caller can abandon the stream before close(), it may opt in to
/// Java BufferedOutputStream's behavior of discarding the pending bytes.
/// Already committed writes and an explicit close are unaffected.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn createVCFWriterWithClosePolicy(
    outPath: &std::path::Path,
    referenceDictionary: Option<ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>,
    createMD5: bool,
    options: impl IntoIterator<Item = ruhtsjdk::htsjdk::variant::variantcontext::writer::Options>,
    warn: impl FnOnce(&str),
    discardUnflushedOnDrop: bool,
) -> HtsResult<Box<dyn ruhtsjdk::htsjdk::variant::variantcontext::writer::VariantContextWriter>> {
    use ruhtsjdk::htsjdk::{
        samtools::util::RuntimeIOException,
        variant::variantcontext::writer::{OutputType, VariantContextWriterBuilder},
    };
    fn writerFailure(e: std::io::Error) -> Failure {
        if e.get_ref().is_some_and(|cause| cause.is::<RuntimeIOException>()) {
            crate::queryname_sam::exception("htsjdk.samtools.util.RuntimeIOException", e)
        } else {
            crate::variant_walker_base_native::writerError(e)
        }
    }

    let mut builder = VariantContextWriterBuilder::new();
    builder.setDiscardUnflushedOnDrop(discardUnflushedOnDrop);
    builder.clearOptions().setOutputPath(outPath).map_err(writerFailure)?;
    if VariantContextWriterBuilder::determineOutputTypeFromFile(outPath).map_err(writerFailure)?
        == OutputType::UNSPECIFIED
    {
        let name = outPath.file_name().unwrap_or_default().to_string_lossy();
        let suffix = name.rsplit(['/', '\\']).next()
            .and_then(|file| file.rsplit_once('.')).map_or("", |(_, suffix)| suffix);
        warn(&format!(
            "Can't determine output variant file format from output file extension \"{suffix}\". Defaulting to VCF."
        ));
        builder.setOutputFileType(OutputType::VCF).map_err(writerFailure)?;
    }
    if createMD5 {
        builder.setCreateMD5(true);
    }
    if let Some(dictionary) = referenceDictionary {
        builder.setReferenceDictionary(dictionary);
    }
    for option in options {
        builder.setOption(option);
    }
    builder.build().map_err(writerFailure)
}
