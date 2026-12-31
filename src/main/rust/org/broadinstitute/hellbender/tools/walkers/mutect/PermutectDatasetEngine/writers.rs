//! Adapt Mutect2's existing read and fragment projections for Permutect.
use super::{DatasetEvidence, PermutectDatasetEngine};
use crate::{
    allele_likelihoods_native::{bestAllelesBreakingTies, GroupedEvidence, MarginalizedReads},
    assembly_based_caller_utils_native::ActiveHaplotype,
    assembly_complexity::{EventRef, HaplotypeRef},
    called_haplotypes_native::MappedHaplotype,
    failure::HtsResult,
    featurized_read_sets::ReadEvidence,
    likelihood_matrix::LikelihoodMatrix,
    mutect2::Traversal,
    reference_bases,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{samtools::SAMRecord, variant::variantcontext::VariantContext};
use rupicard_jdk::java::util::random::Random;
use std::{
    borrow::Cow,
    collections::{HashMap, HashSet},
};

pub(crate) struct Datasets {
    writers: Vec<(bool, PermutectDatasetEngine<'static>)>,
    tumor: HashSet<String>,
    shuffle: Random,
}

impl Datasets {
    pub(crate) fn open(run: &Traversal<'_>) -> HtsResult<Option<Self>> {
        let m = run.mtac;
        if m.permutectTrainingDataset.is_none() && m.permutectTestDataset.is_none() {
            return Ok(None);
        }
        let mut writers = Vec::new();
        for (train, path) in [
            (true, &m.permutectTrainingDataset),
            (false, &m.permutectTestDataset),
        ] {
            if let Some(p) = path {
                let writer = PermutectDatasetEngine::withDictionary(
                    p,
                    train,
                    m.maxPermutectRefCount,
                    m.maxPermutectAltCount,
                    m.permutectNonArtifactRatio,
                    m.normalSamples.iter().cloned().collect(),
                    run.header,
                    Cow::Owned(run.indexDictionary.clone()),
                )?;
                writers.push((train, writer));
            }
        }
        let tumor = run
            .sampleNames
            .iter()
            .copied()
            .filter(|s| m.isTumorSample(s))
            .map(str::to_owned)
            .collect();
        // Downsampling must not advance the caller or training-label streams.
        Ok(Some(Self {
            writers,
            tumor,
            shuffle: crate::utils::newRandomGenerator(),
        }))
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add(
        &mut self,
        run: &Traversal<'_>,
        vc: &VariantContext,
        merged_start: i32,
        window_start: i32,
        window: &[u8],
        truth: &[Option<Vec<VariantContext>>; 2],
        haps: &[MappedHaplotype<'_>],
        groups: &[GroupedEvidence<'_>],
        calls: &[MarginalizedReads<'_>],
        reads: &[&[Cow<'_, SAMRecord>]],
    ) -> HtsResult<()> {
        let (from, to) = reference_bases::annotate(
            vc.getStart(),
            window_start,
            i32::try_from(window.len()).map_err(internal)?,
        );
        let bases = window
            .get(from as usize..to as usize)
            .ok_or_else(|| internal("Missing reference context for Permutect"))?;
        let mut reference = std::str::from_utf8(bases).map_err(internal)?.to_owned();
        reference.push_str(&"N".repeat(reference_bases::padding(to - from) as usize));
        let events = haps
            .iter()
            .map(|h| {
                h.getEventMap()
                    .getEvents()
                    .map(|e| EventRef {
                        start: e.getStart(),
                        end: e.getEnd(),
                        reference: e.refAllele(),
                        alternate: e.altAllele(),
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let haplotypes = haps
            .iter()
            .zip(&events)
            .map(|(h, es)| HaplotypeRef {
                bases: h.haplotype.getBases(),
                events: es,
            })
            .collect::<Vec<_>>();
        let referenceIndex = haps.iter().position(|h| h.haplotype.isReference());
        let mut support = Vec::new();
        let (mut tumorReads, mut normalReads) = (Vec::new(), Vec::new());
        for (s, group) in groups.iter().enumerate() {
            let rows = group
                .likelihoods
                .iter()
                .map(Vec::as_slice)
                .collect::<Vec<_>>();
            let matrix = LikelihoodMatrix::new(
                &rows,
                i32::try_from(group.fragments.len()).map_err(internal)?,
            )
            .map_err(internal)?;
            let mut bestHaps = HashMap::new();
            for (frag, best) in group.fragments.iter().zip(bestAllelesBreakingTies(
                matrix,
                referenceIndex,
                group.isNaturalLog,
            )) {
                let h = best
                    .allele
                    .ok_or_else(|| internal("Missing best haplotype for Permutect fragment"))?;
                support.push(h);
                for &read in frag.getReads() {
                    bestHaps.insert(std::ptr::from_ref(read), haplotypes[h].bases);
                }
            }
            let call = &calls[s];
            let rows = call.rows().iter().map(Vec::as_slice).collect::<Vec<_>>();
            let matrix = LikelihoodMatrix::new(
                &rows,
                i32::try_from(call.evidence().len()).map_err(internal)?,
            )
            .map_err(internal)?;
            let target = if self.tumor.contains(run.sampleNames[s]) {
                &mut tumorReads
            } else {
                &mut normalReads
            };
            for (&idx, best) in call.evidence().iter().zip(bestAllelesBreakingTies(
                matrix,
                Some(0),
                call.isNaturalLog,
            )) {
                let read = reads[s]
                    .get(idx)
                    .ok_or_else(|| internal("Missing read for Permutect evidence"))?
                    .as_ref();
                target.push(ReadEvidence {
                    read,
                    allele: best.allele,
                    confidence: best.confidence,
                    bestHaplotype: bestHaps.get(&std::ptr::from_ref(read)).copied(),
                });
            }
        }
        let evidence = DatasetEvidence {
            tumorSamples: &self.tumor,
            likelihoodAlleles: vc.getAlleles(),
            normalReads: &normalReads,
            tumorReads: &tumorReads,
            haplotypes: &haplotypes,
            referenceIndex,
        };
        for (train, writer) in &mut self.writers {
            let records = truth[usize::from(!*train)].as_ref().map(|records| {
                records
                    .iter()
                    .filter(|v| v.getStart() <= merged_start && v.getEnd() >= merged_start)
                    .cloned()
                    .collect::<Vec<_>>()
            });
            writer.addData(
                &reference,
                vc,
                records.as_deref(),
                &evidence,
                support.iter().copied(),
                run.mtac.permutectDatasetMode,
                &mut self.shuffle,
                |m| eprintln!("{m}"),
            )?;
        }
        Ok(())
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        let mut result = Ok(());
        for (_, w) in self.writers {
            result = result.and(w.close());
        }
        result
    }
}
