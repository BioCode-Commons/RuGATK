//! Diploid GnarlyGenotyper finalization after the source has merged alleles.
//! Keep raw database annotations distinct from the emitted VCF attributes.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::{formatFourDecimals, formatThreeDecimals},
    as_qual_by_depth_native as asQD,
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::makeGenotypeCall,
    gatk_vcf_constants::*,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_counts::GenotypeCounts,
    genotype_gvcfs_native::{genotypingMath, log10},
    rms_mapping_quality_native::finalizeRawMQ,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeBuilder, GenotypeLikelihoods as GL, GenotypesContext,
    VariantAttribute as Value, VariantContext as VC, VariantContextBuilder as Builder,
};
use std::sync::Arc;

pub(crate) struct GnarlyGenotyperEngine {
    pub keepAllSites: bool,
    pub maxAltAllelesToOutput: i32,
    pub stripASAnnotations: bool,
}

fn secondSmallestMinusSmallest(values: &[i32]) -> i32 {
    if values.len() < 2 {
        return 0;
    }
    let (mut min, mut next) = (i32::MAX, i32::MAX);
    for &value in values {
        if value < min {
            next = min;
            min = value;
        } else if value < next {
            next = value;
        }
    }
    next.wrapping_sub(min)
}

fn intList(vc: &VC, key: &str) -> HtsResult<Vec<i32>> {
    Ok(vc
        .getAttributeAsIntList(key, 0)
        .map_err(internal)?
        .into_iter()
        .map(Option::unwrap_or_default)
        .collect())
}

fn getSBFieldAsIntArray(raw: Value) -> HtsResult<[i32; 4]> {
    let values = match raw {
        Value::Integers(values) => values,
        other => other
            .to_string()
            .trim_matches(['[', ']'])
            .split(',')
            .map(|f| f.trim().parse::<i32>().map_err(internal))
            .collect::<HtsResult<Vec<_>>>()?,
    };
    values
        .try_into()
        .map_err(|_| internal("Invalid number of SB FORMAT fields"))
}

fn trimASAnnotation(raw: &str, alts: usize) -> String {
    let mut values = raw.split(',');
    (0..alts)
        .map(|_| values.next().unwrap_or("."))
        .collect::<Vec<_>>()
        .join(",")
}

impl GnarlyGenotyperEngine {
    pub(crate) fn lowQuality(vc: &VC) -> HtsResult<VC> {
        let mut builder = finalizeRawMQ(vc)?;
        builder
            .filter(LOW_QUAL_FILTER_NAME)
            .map_err(internal)?
            .attribute(AC_ADJUSTED_KEY, 0);
        builder.makeOwned().map_err(internal)
    }
    pub(crate) fn finalizeGenotype(
        &self,
        vc: &VC,
        mut db: Option<&mut Builder>,
    ) -> HtsResult<Option<VC>> {
        let qual = if vc.hasAttribute(RAW_QUAL_APPROX_KEY) {
            vc.getAttributeAsInt(RAW_QUAL_APPROX_KEY, 0)
                .map_err(internal)?
        } else if vc.hasAttribute(AS_RAW_QUAL_APPROX_KEY) {
            asQD::parseQualList(vc)?
                .into_iter()
                .fold(0i32, i32::wrapping_add)
        } else {
            0
        } as f64;
        let hasSnpAllele = vc
            .getAlternateAlleles()
            .iter()
            .any(|a| a != &Allele::SPAN_DEL && a.length() == vc.getReference().length());
        let logPrior = log10(if hasSnpAllele { 0.001 } else { 0.000125 });
        if qual < 30.0 - 10.0 * logPrior {
            return self.keepAllSites.then(|| Self::lowQuality(vc)).transpose();
        }
        let mut out = finalizeRawMQ(vc)?;
        let alleles = vc.getAlleles();
        let removeNonRef = alleles.contains(&Allele::NON_REF_ALLELE);
        if removeNonRef && alleles.last() != Some(&Allele::NON_REF_ALLELE) {
            return Err(internal(format!("java.lang.IllegalStateException: This tool assumes that the NON_REF allele is listed last, as in HaplotypeCaller GVCF output, but that was not the case at position {}:{}.",vc.getContig(),vc.getStart())));
        }
        let targets = &alleles[..alleles.len() - usize::from(removeNonRef)];
        for key in [
            AS_RAW_BASE_QUAL_RANK_SUM_KEY,
            AS_RAW_MAP_QUAL_RANK_SUM_KEY,
            AS_RAW_READ_POS_RANK_SUM_KEY,
            AS_RAW_RMS_MAPPING_QUALITY_KEY,
            AS_SB_TABLE_KEY,
        ] {
            if vc.hasAttribute(key) {
                if !self.stripASAnnotations {
                    return Err(Failure(
                        69,
                        format!("Native GnarlyGenotyper cannot yet finalize {key}"),
                    ));
                }
                if !self.keepAllSites {
                    out.rmAttribute(key);
                }
            }
        }
        if vc.hasAttribute(AS_RAW_QUAL_APPROX_KEY) {
            let mut asValue = vc.getAttributeAsString(AS_QUAL_BY_DEPTH_KEY, None);
            if !self.stripASAnnotations {
                if let Some(attrs) = asQD::finalizeRawData(
                    vc,
                    vc.getAttributes(),
                    &mut crate::utils::getRandomGenerator(),
                )? {
                    for (key, value) in attrs {
                        if key == AS_QUAL_BY_DEPTH_KEY {
                            asValue = Some(value.to_string());
                        } else {
                            out.attribute(key, value);
                        }
                    }
                }
            }
            if let Some(value) = asValue {
                out.attribute(
                    AS_QUAL_BY_DEPTH_KEY,
                    trimASAnnotation(&value, targets.len() - 1),
                );
            } else {
                // trimASAnnotation returns null when finalizing was disabled.
                // A null INFO attribute is serialized as ".", not an absent key.
                out.attribute(AS_QUAL_BY_DEPTH_KEY, Value::Null);
            }
            if !self.keepAllSites {
                out.rmAttribute(AS_RAW_QUAL_APPROX_KEY);
            }
        }
        if vc.hasAttribute(VARIANT_DEPTH_KEY) {
            let dp = vc
                .getAttributeAsInt(VARIANT_DEPTH_KEY, 0)
                .map_err(internal)?;
            out.attribute(QUAL_BY_DEPTH_KEY, qual / f64::from(dp))
                .log10PError(qual / -10.0 - logPrior);
        }
        if !self.keepAllSites {
            out.rmAttribute(RAW_QUAL_APPROX_KEY);
        }
        let mut sb = [0; 4];
        let mut ac = vec![0; targets.len()];
        let mut counts = [0; 3];
        let hasCounts = vc.hasAttribute(RAW_GENOTYPE_COUNT_KEY);
        let called = self.iterateOnGenotypes(
            vc,
            targets,
            &mut ac,
            &mut sb,
            removeNonRef,
            (!hasCounts).then_some(&mut counts),
        )?;
        let total = ac.iter().copied().fold(0i32, i32::wrapping_add);
        if vc.hasGenotypes() {
            let ac = &ac[1..];
            let af = ac
                .iter()
                .map(|&count| f64::from(count) / f64::from(total))
                .collect::<Vec<_>>();
            for builder in std::iter::once(&mut out).chain(db.as_deref_mut()) {
                if ac.len() == 1 {
                    builder.attribute("AC", ac[0]).attribute("AF", af[0]);
                } else {
                    builder
                        .attribute("AC", Value::Integers(ac.to_vec()))
                        .attribute("AF", Value::Doubles(af.clone()));
                }
                builder.attribute("AN", total);
            }
        } else if vc.hasAttribute(SB_TABLE_KEY) {
            sb = intList(vc, SB_TABLE_KEY)?
                .try_into()
                .map_err(|_| internal("Invalid SB_TABLE field"))?;
        }
        let math = genotypingMath();
        if hasCounts || vc.hasGenotypes() {
            if hasCounts {
                counts = intList(vc, RAW_GENOTYPE_COUNT_KEY)?
                    .try_into()
                    .map_err(|_| internal("Invalid RAW_GT_COUNT field"))?;
            }
            counts[0] = (total / 2)
                .wrapping_sub(counts[1])
                .wrapping_sub(counts[2])
                .max(0);
            let [refs, hets, homs] = counts.map(f64::from);
            let (_, eh) = crate::excess_het_native::calculateEH(
                GenotypeCounts::new(refs, hets, homs),
                total / 2,
                &math,
            )?;
            out.attribute(EXCESS_HET_KEY, formatFourDecimals(eh))
                .rmAttribute(RAW_GENOTYPE_COUNT_KEY);
            if let Some(raw) = db.as_deref_mut() {
                raw.attribute(
                    RAW_GENOTYPE_COUNT_KEY,
                    counts.map(|n| n.to_string()).join(","),
                );
            }
        }
        out.attribute(
            FISHER_STRAND_KEY,
            formatThreeDecimals(crate::fisher_strand::native::phredForTable(sb, &math)?),
        )
        .attribute(
            STRAND_ODDS_RATIO_KEY,
            formatThreeDecimals(crate::strand_odds_ratio::native::calculateSOR(sb, f64::ln)),
        )
        .genotypes(called);
        if let Some(raw) = db {
            raw.attribute(SB_TABLE_KEY, Value::Integers(sb.to_vec()))
                .noGenotypes()
                .alleles(targets);
        }
        if let Some(raw) = vc.getAttributeAsString(AS_VARIANT_DEPTH_KEY, None) {
            if let Some(values) = asQD::finalizeRawGVCFVarDPValues(&raw, targets.len()) {
                out.attribute(AS_ALT_ALLELE_DEPTH_KEY, values);
            }
            out.rmAttribute(AS_VARIANT_DEPTH_KEY);
        }
        out.alleles(targets);
        Ok(Some(out.makeOwned().map_err(internal)?))
    }

    fn iterateOnGenotypes(
        &self,
        vc: &VC,
        targets: &[Allele],
        ac: &mut [i32],
        sb: &mut [i32; 4],
        removeNonRef: bool,
        mut counts: Option<&mut [i32; 3]>,
    ) -> HtsResult<GenotypesContext> {
        let maximumAlleleCount = vc.getAlleles().len() as i32;
        let mut merged = Vec::new();
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            let mut b = GenotypeBuilder::fromGenotype(g);
            if g.getAlleles().contains(&Allele::NON_REF_ALLELE) {
                b.alleles(vec![Allele::NO_CALL; g.getPloidy() as usize])
                    .noGQ();
            } else if !g.hasPL() && !g.hasAD() && g.isNoCall() {
                b.alleles(vec![Allele::NO_CALL; 2]).noGQ();
            }
            if removeNonRef {
                if let Some(ad) = g.getAD() {
                    b.ADFromSlice(
                        ad.get(..targets.len())
                            .ok_or_else(|| internal("AD is shorter than target alleles"))?,
                    );
                }
            }
            if let Some(old) = g.getPL() {
                // Java assumes the last allele contributes no retained PLs, even
                // for a Hail record without a trailing symbolic non-reference.
                let n = if maximumAlleleCount <= self.maxAltAllelesToOutput.wrapping_add(1)
                    && g.getPloidy() == 2
                {
                    crate::genotype_index_calculator::genotypeCount(
                        2,
                        (maximumAlleleCount - 1) as u32,
                    )
                    .map_err(internal)?
                } else {
                    GL::numLikelihoods(maximumAlleleCount - 1, g.getPloidy()).map_err(internal)?
                };
                let pl = old
                    .get(..n as usize)
                    .ok_or_else(|| internal("PL is shorter than the genotype count"))?;
                b.PLFromSlice(pl).GQ(secondSmallestMinusSmallest(pl));
                let likelihoods = GL::fromPLs(pl);
                let gls = likelihoods.getAsVector().map_err(internal)?;
                let best = gls.map_or(0, |gl| {
                    (1..gl.len()).fold(0, |k, i| if gl[i] > gl[k] { i } else { k })
                });
                let gq = if gls.is_some_and(|gl| !gl.is_empty()) {
                    GL::getGQLog10FromLikelihoods(best as i32, gls).map_err(internal)?
                } else {
                    0.0
                };
                makeGenotypeCall(
                    &mut b,
                    GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
                    gls,
                    best,
                    gq,
                    targets,
                    g,
                )?;
            } else if g.hasGQ() && g.getGQ() == 0 {
                makeGenotypeCall(
                    &mut b,
                    GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
                    None,
                    0,
                    0.0,
                    targets,
                    g,
                )?;
            }
            let mut attrs = g.getExtendedAttributes();
            attrs.remove(MIN_DP_FORMAT_KEY);
            b.attributes(&attrs).map_err(internal)?;
            let called = b.into_genotype();
            if let Some(value) = g.getAnyAttribute(STRAND_BIAS_BY_SAMPLE_KEY) {
                for (sum, n) in sb.iter_mut().zip(getSBFieldAsIntArray(value)?) {
                    *sum = sum.wrapping_add(n);
                }
            }
            for a in called.getAlleles() {
                if let Some(i) = targets.iter().position(|x| x == a) {
                    ac[i] = ac[i].wrapping_add(1);
                }
            }
            if let Some(raw) = counts.as_deref_mut() {
                let n = g.getAlleles().iter().filter(|a| !a.isReference()).count();
                let v = raw
                    .get_mut(n)
                    .ok_or_else(|| internal("Genotype is not diploid"))?;
                *v = v.wrapping_add(1);
            }
            merged.push(Arc::new(called));
        }
        Ok(GenotypesContext::fromGenotypes(merged))
    }
}
