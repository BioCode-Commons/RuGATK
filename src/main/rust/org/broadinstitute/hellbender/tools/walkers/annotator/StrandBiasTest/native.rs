//! GenotypeGVCFs strand bias from the per-sample SB values.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::STRAND_BIAS_BY_SAMPLE_KEY,
    reference_confidence_variant_context_merger_native::parseDepth,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypesContext, VariantAttribute as Value};

#[derive(Clone, Copy, Default)]
pub struct StrandTables {
    pub fisher: [i32; 4],
    pub odds: [i32; 4],
}

fn unexpected() -> Failure {
    Failure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: Unexpected SB type".into(),
    )
}

fn encodeSBBS(value: &Value) -> HtsResult<[i32; 4]> {
    let mut result = [0; 4];
    match value {
        Value::String(s) => {
            // StringTokenizer ignores empty tokens and reads just four.
            let mut fields = s.split(',').filter(|s| !s.is_empty());
            for dest in &mut result {
                let field = fields.next()
                    .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
                *dest = parseDepth(field)?;
            }
        }
        Value::List(items) => {
            let strings = match items.first() {
                Some(Value::String(_)) => true,
                Some(Value::Integer(_)) => false,
                None => return Err(Failure(3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into())),
                _ => return Err(unexpected()),
            };
            for (i, item) in items.iter().enumerate() {
                let x = match item {
                    Value::Integer(n) => *n,
                    Value::String(s) if strings => parseDepth(s)?,
                    Value::Null => return Err(Failure(3, "java.lang.NullPointerException".into())),
                    other if strings => parseDepth(&other.to_string())?,
                    _ => return Err(Failure(3, "java.lang.ClassCastException".into())),
                };
                if let Some(dest) = result.get_mut(i) {
                    *dest = x;
                } else if !strings {
                    break;
                }
            }
            if items.len() > result.len() {
                return Err(Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 4 out of bounds for length 4".into()));
            }
        }
        Value::Null => return Err(Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of ",
            "\"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null"
        ).into())),
        _ => return Err(unexpected()),
    }
    Ok(result)
}

/// FS and SOR read the same samples. Decode each SB once and preserve
/// both strict thresholds. No SB data is distinct from an all-zero table.
pub fn getTableFromSamples(genotypes: &GenotypesContext) -> HtsResult<Option<StrandTables>> {
    let mut tables = StrandTables::default();
    let mut found = false;
    for g in genotypes
        .iterator()
        .map_err(|e| Failure(3, e.to_string()))?
    {
        let Some(data) = g.withExtendedAttribute(STRAND_BIAS_BY_SAMPLE_KEY, |sb| {
            sb.map(encodeSBBS).transpose()
        })?
        else {
            continue;
        };
        found = true;
        tables.addSample(data);
    }
    Ok(found.then_some(tables))
}

/// One HC sample, with ordinary (non-inverse) alleles. Choose the best
/// allele from the original matrix *before* checking membership in the
/// called set. In contrast, FORMAT/AD marginalizes to the call first.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn getContingencyTable(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    alleles: &[ruhtsjdk::htsjdk::variant::variantcontext::Allele],
    likelihoods: crate::genotyping_data::SampleMatrix<'_>,
    isNaturalLog: bool,
    isReverseStrand: impl FnMut(usize) -> HtsResult<bool>,
) -> HtsResult<[i32; 4]> {
    getContingencyTableWithAlleles(
        vc, alleles, likelihoods, isNaturalLog, isReverseStrand, |_, _, _| {},
    )
}

/// FORMAT/SB and AS_SB_TABLE select the same informative evidence on
/// the complete matrix. Report the matching VC slot before collapsing
/// all alternate alleles into one pair of strand counts for FORMAT/SB.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn getContingencyTableWithAlleles(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    alleles: &[ruhtsjdk::htsjdk::variant::variantcontext::Allele],
    likelihoods: crate::genotyping_data::SampleMatrix<'_>,
    isNaturalLog: bool,
    mut isReverseStrand: impl FnMut(usize) -> HtsResult<bool>,
    mut observe: impl FnMut(&ruhtsjdk::htsjdk::variant::variantcontext::Allele, usize, usize),
) -> HtsResult<[i32; 4]> {
    use crate::{
        allele_likelihoods_native::bestAllelesBreakingTies, likelihood_matrix::LikelihoodMatrix,
        variant_walker_base_native::internal,
    };
    if alleles.len() != likelihoods.values.len() {
        return Err(internal("Mismatched allele and likelihood row counts"));
    }
    let rows = likelihoods
        .values
        .iter()
        .map(|row| {
            row.get(..likelihoods.evidenceCount)
                .ok_or_else(|| internal("missing allele likelihood column"))
        })
        .collect::<HtsResult<Vec<_>>>()?;
    let matrix =
        LikelihoodMatrix::new(&rows, likelihoods.evidenceCount as i32).map_err(internal)?;
    let reference = alleles.iter().position(|a| a.isReference());
    let mut sampleTable = [0_i32; 4];
    for (i, ba) in bestAllelesBreakingTies(matrix, reference, isNaturalLog).enumerate() {
        if !ba.isInformative() {
            continue;
        }
        let allele = &alleles[ba.allele.expect("an informative read has an allele")];
        let slot = if allele.equalsWithReferenceState(vc.getReference(), true) {
            0
        } else if let Some(alt) = vc.getAlternateAlleles().iter().position(|a| a == allele) {
            alt + 1
        } else {
            continue;
        };
        let strand = usize::from(isReverseStrand(i)?);
        let index = if slot == 0 { strand } else { 2 + strand };
        sampleTable[index] = sampleTable[index].wrapping_add(1);
        observe(allele, slot, strand);
    }
    Ok(sampleTable)
}

impl StrandTables {
    /// The FS minimum is strictly greater than two per sample. SOR includes
    /// every nonempty sample. Both use the same unfiltered likelihood table.
    pub fn addSample(&mut self, data: [i32; 4]) {
        let total = data.into_iter().fold(0i32, i32::wrapping_add);
        if total > 0 {
            for (dst, x) in self.odds.iter_mut().zip(data) {
                *dst = dst.wrapping_add(x);
            }
        }
        if total > 2 {
            for (dst, x) in self.fisher.iter_mut().zip(data) {
                *dst = dst.wrapping_add(x);
            }
        }
    }
}
