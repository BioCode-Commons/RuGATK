//! Per-sample DRAGEN likelihoods. Read IDs in both lists index the same HC SAMRecord pool.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_matrix_mapper::AlleleLikelihoodMatrixMapper,
    allele_likelihoods::GenotypingLikelihoods as Evidence,
    allele_list::{invalid, AlleleList},
    dragen_mapping_quality_read_transformer::mapMappingQualityToPhredLikelihoodScore,
    dragstr_params::DragstrParams,
    dragstr_reference_analyzer::DragstrReferenceAnalyzer,
    gatk_exception::GATKException,
    genotype_likelihood_calculator::computeLog10GenotypeLikelihoods,
    genotype_likelihood_calculator_dragen::{
        calculateBQDLikelihoods, calculateFRDLikelihoods, maximum,
    },
    genotyping_data::{sampleError, GenotypingData},
    genotyping_likelihoods::GenotypingLikelihoods,
    genotyping_model::GenotypingModel,
    pairhmm::Log10Math,
    read_utils::{getReadIndexForReferenceCoordinateInCigar, getSoftEnd, getSoftStart},
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
    sample_list::SampleList,
};
use jni::{
    objects::{GlobalRef, JByteArray},
    JNIEnv,
};
use std::{cell::Cell, cmp::Ordering};

pub const FLAT_SNP_HET_PRIOR: f64 = 34.77;
pub const BQD_HOMOPOLYMER_PHRED_ADJUSTMENT_FACTOR: f64 = 5.0;

pub struct DRAGENGenotypesModel<'a, 'vm, 'r> {
    math: &'a Log10Math<'vm>,
    computeBQD: bool,
    computeFRD: bool,
    allelePadding: i32,
    maxEffectiveDepthAdjustment: i32,
    dragstrParams: Option<&'a DragstrParams>,
    read: &'a Evidence<'r>,
    readsBySample: &'a [&'a [GlobalRef]],
}

impl<'a, 'vm, 'r> DRAGENGenotypesModel<'a, 'vm, 'r> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        math: &'a Log10Math<'vm>,
        useBQDModel: bool,
        useFRDModel: bool,
        allelePadding: i32,
        maxEffectiveDepthAdjustment: i32,
        dragstrParams: Option<&'a DragstrParams>,
        read: &'a Evidence<'r>,
        readsBySample: &'a [&'a [GlobalRef]],
    ) -> HtsResult<Self> {
        if !(useBQDModel || useFRDModel) {
            return Err(GATKException::new("DRAGENGenotypesModel is intended for computing BQD/FRD adjustments but both BQD and FRD are disabled, use IndependentSamplesGenotypesModel instead".into()).into_failure());
        }
        Ok(Self {
            math,
            computeBQD: useBQDModel,
            computeFRD: useFRDModel,
            allelePadding,
            maxEffectiveDepthAdjustment,
            dragstrParams,
            read,
            readsBySample,
        })
    }
}

impl<'a> GenotypingModel for DRAGENGenotypesModel<'a, '_, '_> {
    type DragstrReferenceAnalyzer = DragstrReferenceAnalyzer<'a>;

    fn calculateLikelihoods<'b>(
        &self,
        env: &mut JNIEnv,
        genotypingAlleles: &'b [GlobalRef],
        data: &GenotypingData<'b>,
        paddedReference: &[u8],
        offsetForRefIntoEvent: i32,
        dragstrs: Option<&Self::DragstrReferenceAnalyzer>,
    ) -> HtsResult<GenotypingLikelihoods<'b>> {
        let api = if let Some(strs) = dragstrs {
            let pos = offsetForRefIntoEvent.wrapping_add(1);
            let period = strs.period(pos)?;
            let repeats = strs.repeatLength(pos)?;
            self.dragstrParams
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
                .api(period, repeats)?
        } else {
            FLAT_SNP_HET_PRIOR
        };
        let permutation = data.permutation(env, genotypingAlleles)?;
        let mapper = AlleleLikelihoodMatrixMapper::new(&permutation);
        let count = data.numberOfSamples();
        let model = data.ploidyModel();
        let mut likelihoods = Vec::with_capacity(count as usize);
        let mut rows = Vec::with_capacity(genotypingAlleles.len());
        let variantOffset = self
            .read
            .getVariantCallingSubsetApplied()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
            .getStart()
            .wrapping_add(self.allelePadding);
        let methods = Methods::new(env)?;
        for sampleIndex in 0..count {
            let s = sampleIndex as usize;
            let sample = self
                .read
                .samples
                .get(s)
                .ok_or_else(|| invalid("sampleIndex"))?;
            let pool = self
                .readsBySample
                .get(s)
                .ok_or_else(|| invalid("sampleIndex"))?;
            let (mut forward, mut reverse) = (Vec::new(), Vec::new());
            let active = sample
                .sampleEvidence()
                .iter()
                .enumerate()
                .map(|(i, &id)| (i as i32, id));
            let filtered = sample.filteredSampleEvidence().iter().map(|&id| (-1, id));
            for (index, id) in active.chain(filtered) {
                let record = pool.get(id).ok_or_else(|| invalid("readIndex"))?;
                let item = DragenReadContainer::new(env, &methods, record, variantOffset, index)?;
                if item.isReverseStrand() {
                    reverse.push(item);
                } else {
                    forward.push(item);
                }
            }
            sortByFeatherEnd(env, &mut forward)?;
            sortByFeatherEnd(env, &mut reverse)?;
            let ploidy = model.samplePloidy(sampleIndex).map_err(sampleError)?;
            let matrix = mapper.mapAlleles(data.readLikelihoods().sampleMatrix(s), &mut rows)?;
            let mut baseline =
                computeLog10GenotypeLikelihoods(ploidy as u32, matrix, self.math, env)
                    .map_err(|e| Failure(3, e))?;
            if self.computeBQD {
                let bqd = calculateBQDLikelihoods(
                    env,
                    self.math,
                    ploidy,
                    matrix,
                    genotypingAlleles,
                    &forward,
                    &reverse,
                    paddedReference,
                    offsetForRefIntoEvent,
                )?;
                applyLikelihoodsAdjusmentToBaseline(env, &mut baseline, "BQD", &bqd)?;
            }
            if self.computeFRD {
                // Both strands, including filtered reads, participate in threshold discovery.
                forward.append(&mut reverse);
                let frd = calculateFRDLikelihoods(
                    env,
                    self.math,
                    ploidy,
                    matrix,
                    genotypingAlleles,
                    &baseline,
                    &mut forward,
                    FLAT_SNP_HET_PRIOR,
                    api,
                    self.maxEffectiveDepthAdjustment,
                )?;
                applyLikelihoodsAdjusmentToBaseline(env, &mut baseline, "FRD", &frd)?;
            }
            likelihoods.push(env.with_local_frame(8, |env| -> HtsResult<_> {
                let values = env.new_double_array(baseline.len() as i32)?;
                env.set_double_array_region(&values, 0, &baseline)?;
                let gl = env
                    .call_static_method(
                        "htsjdk/variant/variantcontext/GenotypeLikelihoods",
                        "fromLog10Likelihoods",
                        "([D)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                        &[(&values).into()],
                    )?
                    .l()?;
                Ok(env.new_global_ref(gl)?)
            })?);
        }
        GenotypingLikelihoods::new(genotypingAlleles, model, likelihoods)
    }
}

fn applyLikelihoodsAdjusmentToBaseline(
    env: &mut JNIEnv,
    initial: &mut [f64],
    name: &str,
    adjustment: &[f64],
) -> HtsResult<()> {
    if initial.len() != adjustment.len() {
        return Err(invalid(match name {
            "BQD" => "Baseline likelihoods table mismatches in length to BQD likelihoods tabble",
            _ => "Baseline likelihoods table mismatches in length to FRD likelihoods tabble",
        }));
    }
    for (v, &x) in initial.iter_mut().zip(adjustment) {
        *v = maximum(env, *v, x)?;
    }
    Ok(())
}

/// Read-only SAM fields are projected once for the duration of a single event.
/// Base quality is fetched only on an equal feather end or in a BQD partition.
pub struct DragenReadContainer<'r> {
    underlyingRead: &'r GlobalRef,
    offsetIntoReadForBaseQuality: i32,
    unclippedEnd: i32,
    indexInLikelihoodsObject: i32,
    reverse: bool,
    featherEnd: i32,
    quality: Cell<Option<i32>>,
    phredPFValue: f64,
}

impl<'r> DragenReadContainer<'r> {
    pub(crate) fn new(
        env: &mut JNIEnv,
        methods: &Methods,
        record: &'r GlobalRef,
        variantOffset: i32,
        indexInLikelihoodsObject: i32,
    ) -> HtsResult<Self> {
        env.with_local_frame(24, |env| {
            let obj = env.new_local_ref(record)?;
            let mut read = ReadData::new(env, methods, obj)?;
            let start = read.getStart()?;
            let cigar = read.getCigarElementsWith(|op, len| {
                crate::cigar_utils::operation(if op == "EQ" { b'=' } else { op.as_bytes()[0] }, len)
            })?;
            let softStart = getSoftStart(start, &cigar);
            let offset =
                getReadIndexForReferenceCoordinateInCigar(softStart, &cigar, variantOffset)
                    .map_or(-1, |pair| pair.0);
            let reverse = read.flags() & 16 != 0;
            let end = if reverse {
                "getUnclippedEnd"
            } else {
                "getUnclippedStart"
            };
            let unclippedEnd = if read.mapped()? {
                read.env
                    .call_method(record.as_obj(), end, "()I", &[])?
                    .i()?
            } else {
                0
            };
            let featherEnd = if reverse {
                let softEnd = getSoftEnd(read.getEnd()?, &cigar);
                unclippedEnd
                    .wrapping_sub(softEnd)
                    .wrapping_add((read.getLength()? as i32).wrapping_sub(offset))
            } else {
                softStart.wrapping_sub(unclippedEnd).wrapping_add(offset)
            };
            Ok(Self {
                underlyingRead: record,
                offsetIntoReadForBaseQuality: offset,
                unclippedEnd,
                indexInLikelihoodsObject,
                reverse,
                featherEnd,
                quality: Cell::new(None),
                phredPFValue: 0.0,
            })
        })
    }

    pub fn getUnclippedPosition(&self) -> i32 {
        self.unclippedEnd
    }
    pub fn getIndexInLikelihoodsObject(&self) -> i32 {
        self.indexInLikelihoodsObject
    }
    pub fn wasFilteredByHMM(&self) -> bool {
        self.indexInLikelihoodsObject == -1
    }
    pub fn hasValidBaseQuality(&self) -> bool {
        self.offsetIntoReadForBaseQuality != -1
    }
    pub fn getBaseQuality(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        if let Some(v) = self.quality.get() {
            return Ok(v);
        }
        let arr = env
            .call_method(
                self.underlyingRead.as_obj(),
                "getBaseQualities",
                "()[B",
                &[],
            )?
            .l()?;
        let arr = env.auto_local(JByteArray::from(arr));
        let mut value = [0i8];
        env.get_byte_array_region(&*arr, self.offsetIntoReadForBaseQuality, &mut value)?;
        let q = i32::from(value[0]);
        self.quality.set(Some(q));
        Ok(q)
    }
    pub fn isReverseStrand(&self) -> bool {
        self.reverse
    }
    pub fn getPhredPFValue(&self) -> f64 {
        self.phredPFValue
    }
    pub fn setPhredPFValue(&mut self, value: f64) {
        self.phredPFValue = value;
    }
    pub fn getPhredScaledMappingQuality(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        let q = env
            .call_method(
                self.underlyingRead.as_obj(),
                "getMappingQuality",
                "()I",
                &[],
            )?
            .i()?;
        mapMappingQualityToPhredLikelihoodScore(env, q)
    }
    fn qualityForTie(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        if self.hasValidBaseQuality() {
            self.getBaseQuality(env)
        } else {
            Ok(0)
        }
    }
}

/// Both ReadFeatherEnd comparators use descending cycle then ascending signed quality.
/// A stable sort retains SAM order and keeps filtered reads after active ties.
pub fn sortByFeatherEnd(env: &mut JNIEnv, reads: &mut [DragenReadContainer]) -> HtsResult<()> {
    let mut error = None;
    reads.sort_by(|a, b| {
        let order = b.featherEnd.wrapping_sub(a.featherEnd).cmp(&0);
        if order != Ordering::Equal || error.is_some() {
            return order;
        }
        match a
            .qualityForTie(env)
            .and_then(|x| b.qualityForTie(env).map(|y| x.cmp(&y)))
        {
            Ok(value) => value,
            Err(e) => {
                error = Some(e);
                Ordering::Equal
            }
        }
    });
    error.map_or(Ok(()), Err)
}
