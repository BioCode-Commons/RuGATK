use super::{
    ar::{AR_INFO_VALUE, AUTOSOMAL_RECESSIVE_GENES},
    filter::FuncotationFilter,
    funcotator_utils::createAlleleToFuncotationMapFromFuncotationVcfAttribute,
    gatk, internal,
    rule::{Context, FuncotationFiltrationRule},
    two_pass::TwoPassFuncotationFilter,
    utils::getTranscriptFuncotations,
    HtsResult, VC,
};

struct HetVariant {
    contig: String,
    start: i32,
    end: i32,
    reference: u8,
    alternates: Vec<Vec<u8>>,
}

impl HetVariant {
    fn from_call(v: &VC) -> Option<Self> {
        // Java compares the two REF objects by identity. Only the canonical
        // one-base alleles are interned by HTSJDK across two VCF traversals.
        let &[reference @ (b'A' | b'C' | b'G' | b'T' | b'N')] = v.getReference().getBases() else {
            return None;
        };
        Some(Self {
            contig: v.getContig().to_owned(),
            start: v.getStart(),
            end: v.getEnd(),
            reference,
            alternates: v
                .getAlternateAlleles()
                .iter()
                .map(|a| a.getDisplayBases().to_vec())
                .collect(),
        })
    }
    fn variantContextsMatch(&self, v: &VC) -> bool {
        v.getContig() == self.contig
            && v.getStart() == self.start
            && v.getEnd() == self.end
            && v.getReference().getBases() == [self.reference]
            && self.alternates.len() == v.getAlternateAlleles().len()
            && v.getAlternateAlleles().iter().all(|a| {
                self.alternates
                    .iter()
                    .any(|bases| bases == a.getDisplayBases())
            })
    }
}
pub(super) struct ArHetvarFilter<'a> {
    pub keys: &'a [&'a str],
    pub gene: String,
    pub transcript: String,
    byGene: [(usize, Vec<HetVariant>); AUTOSOMAL_RECESSIVE_GENES.len()],
    arCompoundHetVariants: Vec<HetVariant>,
    firstPassApplied: bool,
    afterFirstPassApplied: bool,
}
impl<'a> ArHetvarFilter<'a> {
    pub(super) fn new(keys: &'a [&'a str], version: i32) -> Self {
        Self {
            keys,
            gene: format!("Gencode_{version}_hugoSymbol"),
            transcript: format!("Gencode_{version}_annotationTranscript"),
            byGene: Default::default(),
            arCompoundHetVariants: Vec::new(),
            firstPassApplied: false,
            afterFirstPassApplied: false,
        }
    }
    fn buildArHetByGene(&mut self, v: &VC) -> HtsResult<()> {
        let maps = createAlleleToFuncotationMapFromFuncotationVcfAttribute(
            self.keys,
            v,
            &self.transcript,
        )?;
        for map in &maps {
            for fields in getTranscriptFuncotations(map) {
                let Some((_, gene)) = fields.iter().find(|(k, _)| *k == self.gene) else {
                    continue;
                };
                let Some(index) = AUTOSOMAL_RECESSIVE_GENES
                    .iter()
                    .position(|g| *g == gene.as_ref())
                else {
                    continue;
                };
                if v.getHetCount().map_err(internal)? > 0 {
                    let (count, retained) = &mut self.byGene[index];
                    // Count every matching transcript, including non-interned references.
                    *count += 1;
                    retained.extend(HetVariant::from_call(v));
                }
            }
        }
        Ok(())
    }
}
impl TwoPassFuncotationFilter for ArHetvarFilter<'_> {
    fn firstPassApply(&mut self, v: &VC) -> HtsResult<()> {
        self.firstPassApplied = true;
        self.buildArHetByGene(v)
    }
    fn afterFirstPass(&mut self) -> HtsResult<()> {
        if !self.firstPassApplied {
            return Err(gatk(
                "firstPassApply should be called before afterFirstPass",
            ));
        }
        self.afterFirstPassApplied = true;
        for (count, items) in &mut self.byGene {
            if *count > 1 {
                self.arCompoundHetVariants.append(items);
            }
        }
        Ok(())
    }
}
impl FuncotationFilter for ArHetvarFilter<'_> {
    fn getFilterName(&self) -> &'static str {
        AR_INFO_VALUE
    }
}
impl FuncotationFiltrationRule for ArHetvarFilter<'_> {
    fn checkRule(&self, c: &Context<'_, '_>) -> HtsResult<bool> {
        if !self.firstPassApplied {
            return Err(gatk(
                "firstPassApply should be called before this rule is applied",
            ));
        }
        if !self.afterFirstPassApplied {
            return Err(gatk(
                "afterFirstPassApplied should be called before this rule is applied",
            ));
        }
        Ok(self
            .arCompoundHetVariants
            .iter()
            .any(|variant| variant.variantContextsMatch(c.variant)))
    }
}
