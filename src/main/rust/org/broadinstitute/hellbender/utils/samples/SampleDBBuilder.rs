//! SampleDBBuilder.java for a PED file and the sample IDs from VariantEval.
#![allow(non_snake_case)]
use super::{Affection, PedigreeValidationType, Sample, SampleDB, Sex};
use crate::{failure::HtsResult, variant_walker::native::user};

pub(super) struct SampleDBBuilder {
    sampleDB: SampleDB,
    strictness: PedigreeValidationType,
    samplesFromPedigrees: bool,
    firstUnannotated: Option<String>,
}

impl SampleDBBuilder {
    pub(super) fn new(file: Option<&str>, strictness: PedigreeValidationType) -> HtsResult<Self> {
        let sampleDB = SampleDB::createSampleDBFromPedigree(file)?;
        let samplesFromPedigrees = !sampleDB.samples.is_empty();
        Ok(Self { sampleDB, strictness, samplesFromPedigrees, firstUnannotated: None })
    }

    pub(super) fn addSamplesFromSampleNames(&mut self, samples: &[String]) -> HtsResult<()> {
        for id in samples {
            if self.sampleDB.getSample(id).is_none() {
                if self.firstUnannotated.is_none() {
                    self.firstUnannotated = Some(id.clone());
                }
                self.sampleDB.addSample(Sample {
                    id: id.clone(), familyID: None, paternalID: None, maternalID: None,
                    sex: Sex::UNKNOWN, affection: Affection::UNKNOWN,
                })?;
            }
        }
        Ok(())
    }

    pub(super) fn getFinalSampleDB(self) -> HtsResult<SampleDB> {
        if self.samplesFromPedigrees && self.strictness == PedigreeValidationType::STRICT {
            if let Some(id) = self.firstUnannotated {
                return Err(user(format!("Sample {id} found in data sources but not in pedigree files with STRICT pedigree validation")));
            }
        }
        Ok(self.sampleDB)
    }
}
