//! SampleDB.java pedigree operations used by CalculateGenotypePosteriors.
#![allow(non_snake_case)]
#[path = "Sex.rs"] mod sex;
#[path = "Affection.rs"] mod affection;
#[path = "Sample.rs"] mod sample;
#[path = "Trio.rs"] mod trio;
#[path = "PedigreeValidationType.rs"] mod pedigree_validation_type;
#[path = "SampleDBBuilder.rs"] mod sample_db_builder;
pub(crate) use pedigree_validation_type::PedigreeValidationType;
use sample_db_builder::SampleDBBuilder;
#[path = "PedReader.rs"] mod ped_reader;
use affection::Affection;
pub(crate) use sex::Sex;
pub(crate) use sample::Sample;
pub(crate) use trio::Trio;
use crate::{failure::HtsResult, queryname_sam::exception, variant_walker::native::user};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(crate) struct SampleDB {
    // Preserve the insertion order of SampleDB's LinkedHashMap for
    // getFounderIds without changing sorted traversal in getFamilies.
    samples: BTreeMap<String, (usize, Sample)>,
}
impl SampleDB {
    pub(crate) fn createSampleDBFromPedigree(path: Option<&str>) -> HtsResult<Self> {
        let mut db = Self::default();
        if let Some(input) = path {
            let hts = HtsPath::new(input).map_err(user)?;
            let file = hts.toPath().map_err(user)?;
            let bytes = std::fs::read(file).map_err(|_| exception("java.lang.RuntimeException", format!(
                "Could not create open input stream for {input} (as URI {})", hts.getURI()
            )))?;
            ped_reader::parse(&String::from_utf8_lossy(&bytes), &mut db)?;
        }
        Ok(db)
    }

    pub(crate) fn createSampleDBFromPedigreeAndDataSources(
        file: Option<&str>, samples: &[String], strictness: PedigreeValidationType,
    ) -> HtsResult<Self> {
        let mut builder = SampleDBBuilder::new(file, strictness)?;
        builder.addSamplesFromSampleNames(samples)?;
        builder.getFinalSampleDB()
    }

    fn addSample(&mut self, sample: Sample) -> HtsResult<()> {
        if let Some((_, existing)) = self.samples.get_mut(&sample.id) {
            existing.mergeSamples(sample)?;
        } else {
            self.samples.insert(sample.id.clone(), (self.samples.len(), sample));
        }
        Ok(())
    }
    pub(crate) fn getSample(&self, id: &str) -> Option<&Sample> {
        self.samples.get(id).map(|(_, sample)| sample)
    }
    pub(crate) fn getFounderIds(&self) -> impl Iterator<Item = &str> {
        // getParents requires both parents for a trio. A single known
        // parent also excludes a sample from getFounderIds.
        let mut founders: Vec<_> = self.samples.values().filter(|(_, sample)| {
            [&sample.maternalID, &sample.paternalID].into_iter().all(|id| {
                id.as_deref().and_then(|id| self.getSample(id)).is_none()
            })
        }).collect();
        founders.sort_unstable_by_key(|(index, _)| *index);
        founders.into_iter().map(|(_, sample)| sample.id.as_str())
    }
    pub(crate) fn getParents(&self, child: &Sample) -> Option<(&Sample, &Sample)> {
        let mother = self.getSample(child.maternalID.as_deref()?)?;
        let father = self.getSample(child.paternalID.as_deref()?)?;
        Some((mother, father))
    }
    pub(crate) fn getFamilies(&self, ids: Option<&BTreeSet<&str>>) -> BTreeMap<&str, Vec<&Sample>> {
        let mut families = BTreeMap::new();
        for (_, sample) in self.samples.values() {
            if ids.is_some_and(|s| !s.contains(sample.id.as_str())) { continue; }
            if let Some(family) = &sample.familyID {
                families.entry(family.as_str()).or_insert_with(Vec::new).push(sample);
            }
        }
        families
    }
    pub(crate) fn getTrios(&self) -> HtsResult<Vec<Trio>> {
        let mut trios = Vec::new();
        for family in self.getFamilies(None).into_values() {
            for child in family {
                if let Some((mother, father)) = self.getParents(child) {
                    trios.push(Trio::new(mother, father, child)?);
                }
            }
        }
        Ok(trios)
    }
}
