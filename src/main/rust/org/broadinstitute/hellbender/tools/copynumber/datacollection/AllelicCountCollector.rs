//! Collect single-sample allelic counts at covered loci.
#![allow(non_snake_case)]
use crate::copy_number_argument_validation_utils::illegalArgument;
use crate::{
    allelic_count::AllelicCount,
    allelic_count_collection::AllelicCountCollection,
    logging_utils::log,
    nucleotide::{Counter, Nucleotide},
    pileup_element::{CigarIndexError, PileupReadBases, PileupReadQualities},
    read_pileup::ReadPileup,
    reference_types::{Failure, HtsResult},
    sample_locatable_metadata::SampleLocatableMetadata,
    simple_interval::{Locatable, SimpleInterval},
};
use jni::JNIEnv;
use std::sync::Arc;

const NULL: &str = "Null object is not allowed here.";
const LOGGER: &str =
    "org.broadinstitute.hellbender.tools.copynumber.datacollection.AllelicCountCollector";

fn bounds(error: CigarIndexError) -> Failure {
    Failure(3, format!("java.lang.IndexOutOfBoundsException: {error}"))
}

pub struct AllelicCountCollector<M> {
    metadata: Arc<M>,
    allelicCounts: Vec<AllelicCount>,
}
impl<M: SampleLocatableMetadata> AllelicCountCollector<M> {
    pub const BASES: [Nucleotide; 4] = [Nucleotide::A, Nucleotide::C, Nucleotide::G, Nucleotide::T];

    pub fn new(metadata: Option<Arc<M>>) -> HtsResult<Self> {
        Ok(Self {
            metadata: metadata.ok_or_else(|| illegalArgument(NULL))?,
            allelicCounts: Vec::new(),
        })
    }
    pub fn collectAtLocus<R: PileupReadBases + PileupReadQualities + ?Sized>(
        &mut self,
        env: &mut JNIEnv,
        refBase: Option<Nucleotide>,
        pileup: Option<&ReadPileup<R>>,
        locus: Option<&dyn Locatable>,
        minBaseQuality: i32,
    ) -> HtsResult<()> {
        let refBase = refBase.ok_or_else(|| illegalArgument(NULL))?;
        let pileup = pileup.ok_or_else(|| illegalArgument(NULL))?;
        let locus = locus.ok_or_else(|| illegalArgument(NULL))?;
        if minBaseQuality < 0 {
            return Err(illegalArgument(
                "Minimum base quality must be zero or higher.",
            ));
        }
        if !Self::BASES.contains(&refBase) {
            log(env,LOGGER,"warn",&format!("The reference position at {locus} has an unknown base call (value: {}). Skipping...",refBase.encodeAsString()))?;
            return Ok(());
        }
        let mut nucleotideCounter = Counter::new();
        for element in pileup.elements() {
            if !element.isDeletion()
                && i32::from(element.getQual().map_err(bounds)?) >= minBaseQuality
            {
                nucleotideCounter.addByte(element.getBase().map_err(bounds)?);
            }
        }
        let mut totalBaseCount = 0i32;
        for base in Self::BASES {
            totalBaseCount = totalBaseCount.wrapping_add(nucleotideCounter.get(Some(base))? as i32);
        }
        let refReadCount = nucleotideCounter.get(Some(refBase))? as i32;
        let altReadCount = totalBaseCount.wrapping_sub(refReadCount);
        let altBase = if altReadCount == 0 {
            Nucleotide::N
        } else {
            Self::inferAltFromPileupBaseCounts(&nucleotideCounter, refBase)?
        };
        let interval = SimpleInterval::new(locus.getContig(), locus.getStart(), locus.getEnd())
            .map_err(|e| Failure(3, e.to_string()))?;
        self.allelicCounts.push(
            AllelicCount::new(
                Some(Arc::new(interval)),
                refReadCount,
                altReadCount,
                Some(refBase),
                Some(altBase),
            )
            .map_err(illegalArgument)?,
        );
        Ok(())
    }
    pub fn getAllelicCounts(&self, env: &mut JNIEnv) -> HtsResult<AllelicCountCollection<M>> {
        AllelicCountCollection::new(env, self.metadata.clone(), &self.allelicCounts)
    }
    fn inferAltFromPileupBaseCounts(
        baseCounts: &Counter,
        refNucleotide: Nucleotide,
    ) -> HtsResult<Nucleotide> {
        let mut best = (Nucleotide::N, i64::MIN);
        for base in Self::BASES {
            if base != refNucleotide {
                let count = baseCounts.get(Some(base))?;
                // A strict comparison preserves the first nucleotide on a tie.
                if count > best.1 {
                    best = (base, count);
                }
            }
        }
        Ok(best.0)
    }
    pub fn collectFromCollector(
        &mut self,
        env: &mut JNIEnv,
        collector: Option<&Self>,
    ) -> HtsResult<()> {
        if let Some(source) = collector {
            self.allelicCounts
                .extend(source.getAllelicCounts(env)?.intoRecords());
        }
        Ok(())
    }
    pub fn combine(
        env: &mut JNIEnv,
        first: Option<&Self>,
        second: Option<&Self>,
        sampleMetadata: Option<Arc<M>>,
    ) -> HtsResult<Self> {
        let mut result = Self::new(sampleMetadata)?;
        result.collectFromCollector(env, first)?;
        result.collectFromCollector(env, second)?;
        Ok(result)
    }
}
