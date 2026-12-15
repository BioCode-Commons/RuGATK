//! Sequence graph path and cumulative log10 edge probability.
#![allow(non_snake_case)]
use crate::{
    natural_log_utils::unary, path::Path, reference_types::HtsResult, seq_graph::SeqGraph,
};
use jni::JNIEnv;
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
        env: &mut JNIEnv,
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
        env: &mut JNIEnv,
        edgeMultiplicity: i32,
        totalOutgoingMultiplicity: i32,
    ) -> HtsResult<f64> {
        Ok(unary(env, "log10", edgeMultiplicity as f64)?
            - unary(env, "log10", totalOutgoingMultiplicity as f64)?)
    }
    pub fn score(&self) -> f64 {
        self.score
    }
    pub fn isReference(&self) -> bool {
        self.isReference
    }
}

impl KBestHaplotype<'_> {
    pub fn haplotype(&self, env: &mut JNIEnv) -> HtsResult<crate::haplotype::Haplotype> {
        let mut haplotype =
            crate::haplotype::Haplotype::new(env, &self.getBases()?, self.isReference())?;
        haplotype.setScore(self.score());
        Ok(haplotype)
    }
}
