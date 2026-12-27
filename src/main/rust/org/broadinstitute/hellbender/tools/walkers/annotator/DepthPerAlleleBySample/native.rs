//! FORMAT/AD from the allele subset used by HaplotypeCaller. DP can use
//! the informative count for the same genotype without a second traversal.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::bestAllelesBreakingTies,
    depth_per_allele_by_sample::{countInformativeAllele, INITIAL_DEPTH},
    failure::{Failure, HtsResult},
    genotyping_data::SampleMatrix,
    likelihood_matrix::LikelihoodMatrix,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantContext,
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_map::HashMap as JavaMap,
};
use std::cell::OnceCell;

struct Key<'a>(&'a Allele);
impl JavaEq for Key<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}
impl JavaHash for Key<'_> {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}

/// Java collects the linked set into a HashMap before marginalizing.
/// A singleton marginalization can borrow each original matrix row.
pub(crate) struct Subset {
    // (row in likelihoods, slot in VC order)
    pub(crate) order: Vec<(usize, usize)>,
    pub(crate) reference: Option<usize>,
}

pub struct AlleleDepths<'a> {
    pub(crate) vc: &'a VariantContext,
    alleles: &'a [Allele],
    isNaturalLog: bool,
    subset: OnceCell<Option<Subset>>,
}

impl<'a> AlleleDepths<'a> {
    pub fn new(vc: &'a VariantContext, alleles: &'a [Allele], isNaturalLog: bool) -> Self {
        Self {
            vc,
            alleles,
            isNaturalLog,
            subset: OnceCell::new(),
        }
    }

    pub(crate) fn subsetRows(&self) -> HtsResult<Option<&Subset>> {
        if let Some(subset) = self.subset.get() {
            return Ok(subset.as_ref());
        }
        let mut slots = JavaMap::new();
        for (slot, allele) in self.vc.getAlleles().iter().enumerate() {
            let Some(row) = self.alleles.iter().position(|a| a == allele) else {
                let _ = self.subset.set(None);
                return Ok(None);
            };
            slots.put(Key(allele), (row, slot)).map_err(internal)?;
        }
        let order: Vec<_> = slots.values().map_err(internal)?.copied().collect();
        let reference = order
            .iter()
            .position(|&(row, _)| self.alleles[row].isReference());
        let _ = self.subset.set(Some(Subset { order, reference }));
        Ok(self.subset.get().and_then(Option::as_ref))
    }

    /// Expose the marginalized order for other annotations using this exact
    /// singleton subset. Counts themselves always use the VC's allele order.
    pub fn subsetAlleles(&self) -> HtsResult<Option<impl Iterator<Item = &Allele>>> {
        Ok(self
            .subsetRows()?
            .map(|subset| subset.order.iter().map(|&(row, _)| &self.alleles[row])))
    }

    pub fn sample<'s>(
        &'s self,
        gt: &'s Genotype,
        likelihoods: Option<SampleMatrix<'s>>,
    ) -> SampleDepth<'s, 'a> {
        SampleDepth {
            site: self,
            gt,
            likelihoods,
            depth: None,
        }
    }

    pub(crate) fn missing(&self, reason: &str) -> String {
        let display = |a: &[Allele]| {
            a.iter()
                .map(Allele::toString)
                .collect::<Vec<_>>()
                .join(", ")
        };
        format!(
            "VC alleles [{}] {reason} of AlleleLikelihoods alleles [{}]",
            display(self.vc.getAlleles()),
            display(self.alleles)
        )
    }
}

/// Borrows only the matrix for the selected genotype. The cached total
/// expires with this sample, even if the caller recycles a genotype builder.
pub struct SampleDepth<'s, 'a> {
    pub(crate) site: &'s AlleleDepths<'a>,
    pub(crate) gt: &'s Genotype,
    pub(crate) likelihoods: Option<SampleMatrix<'s>>,
    pub(crate) depth: Option<i32>,
}

impl SampleDepth<'_, '_> {
    pub(crate) fn counts(&self, lh: SampleMatrix<'_>) -> HtsResult<Option<Vec<i32>>> {
        let Some(subset) = self.site.subsetRows()? else {
            return Ok(None);
        };
        let rows = subset
            .order
            .iter()
            .map(|&(i, _)| {
                lh.values
                    .get(i)
                    .and_then(|row| row.get(..lh.evidenceCount))
                    .ok_or_else(|| internal("missing allele likelihood row"))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let matrix = LikelihoodMatrix::new(&rows, lh.evidenceCount as i32).map_err(internal)?;
        let mut counts = vec![INITIAL_DEPTH; subset.order.len()];
        for ba in bestAllelesBreakingTies(matrix, subset.reference, self.site.isNaturalLog)
            .filter(|ba| ba.isInformative())
        {
            let (_, slot) = subset.order[ba.allele.expect("an informative read has an allele")];
            counts[slot] = countInformativeAllele(counts[slot]);
        }
        Ok(Some(counts))
    }
}

pub fn annotate(input: &mut SampleDepth<'_, '_>, gb: &mut GenotypeBuilder) -> HtsResult<()> {
    if !input.gt.isCalled() {
        return Ok(());
    }
    let Some(lh) = input.likelihoods else {
        return Ok(());
    };
    let counts = input.counts(lh)?.ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.IllegalArgumentException: {}",
                input.site.missing("not a  subset")
            ),
        )
    })?;
    input.depth = Some(counts.iter().copied().sum());
    gb.AD(counts);
    Ok(())
}
