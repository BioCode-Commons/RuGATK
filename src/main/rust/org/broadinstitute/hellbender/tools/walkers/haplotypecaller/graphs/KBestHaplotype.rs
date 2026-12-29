//! Sequence graph path and cumulative log10 edge probability.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{failure::HtsResult, path::Path, seq_graph::SeqGraph};
use std::ops::Deref;
pub struct KBestHaplotype<'g> {
    path: Path<'g, SeqGraph>,
    score: f64,
    isReference: bool,
}
impl<'g> Deref for KBestHaplotype<'g> {
    type Target = Path<'g, SeqGraph>;
    fn deref(&self) -> &Self::Target {
        &self.path
    }
}
impl<'g> KBestHaplotype<'g> {
    pub(crate) fn new(initialVertex: usize, graph: &'g SeqGraph) -> Self {
        Self {
            path: Path::new(initialVertex, graph),
            score: 0.0,
            isReference: false,
        }
    }
    pub(crate) fn extend(
        &self,
        env: &mut GraphContext,
        edge: usize,
        totalOutgoingMultiplicity: i32,
    ) -> HtsResult<Self> {
        let path = self.path.append(edge)?;
        let weight = &self.getGraph().edgeSet()[edge].weight;
        let score = self.score
            + Self::computeLogPenaltyScore(
                env,
                weight.getMultiplicity(),
                totalOutgoingMultiplicity,
            )?;
        // In 4.7.0.0 the constructor applies &= to the *new object's*
        // default boolean field, without first assigning the parent's value.
        let mut next = Self {
            path,
            score,
            isReference: false,
        };
        next.isReference &= weight.isRef();
        Ok(next)
    }
    pub fn computeLogPenaltyScore(
        env: &mut GraphContext,
        edgeMultiplicity: i32,
        totalOutgoingMultiplicity: i32,
    ) -> HtsResult<f64> {
        {
            use crate::qual_quantizer::log10;
            let _ = env;
            Ok(log10(f64::from(edgeMultiplicity)) - log10(f64::from(totalOutgoingMultiplicity)))
        }
    }
    pub fn score(&self) -> f64 {
        self.score
    }
    pub fn isReference(&self) -> bool {
        self.isReference
    }
}

impl KBestHaplotype<'_> {
    pub fn haplotype(&self) -> HtsResult<crate::haplotype_native::Haplotype> {
        let mut haplotype =
            crate::haplotype_native::Haplotype::new(&self.getBases()?, self.isReference())?;
        haplotype.setScore(self.score());
        Ok(haplotype)
    }
}
