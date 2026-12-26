//! Resolve one evaluator's field annotations once per report table.
//! Rust's static declarations keep the field order without Java reflection.
use super::{
    analysis::{Analysis, Fields},
    data_point::DataPoint,
    evaluator::Module,
    molten::Molten,
    HtsResult,
};
use crate::queryname_sam::exception;

pub(super) struct AnalysisModuleScanner {
    analysis: Analysis,
}
impl AnalysisModuleScanner {
    pub fn scan(module: Module) -> HtsResult<Self> {
        let scanner = Self {
            analysis: module.analysis(),
        };
        scanner.scanFields()?;
        Ok(scanner)
    }

    // The Fields enum rejects more than one map or a mixture of map and
    // scalar declarations at compile time.
    fn scanFields(&self) -> HtsResult<()> {
        if !self.hasMoltenField() && self.getData().is_empty() {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("Datamap is empty for analysis {}", self.analysis.name),
            ));
        }
        Ok(())
    }

    pub fn getAnalysis(&self) -> &Analysis {
        &self.analysis
    }
    pub fn getData(&self) -> &'static [DataPoint] {
        match self.analysis.fields {
            Fields::DataPoints(data) => data,
            Fields::Molten(_) => &[],
        }
    }
    pub fn getMoltenAnnotation(&self) -> Option<&Molten> {
        match &self.analysis.fields {
            Fields::Molten(m) => Some(m),
            Fields::DataPoints(_) => None,
        }
    }
    pub fn getMoltenField(&self) -> Option<&'static str> {
        self.getMoltenAnnotation().map(|m| m.field)
    }
    pub fn hasMoltenField(&self) -> bool {
        self.getMoltenField().is_some()
    }
}
