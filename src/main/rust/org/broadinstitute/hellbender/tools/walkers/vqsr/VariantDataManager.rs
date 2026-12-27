//! Training resources, normalization, and recalibration table generation.
#![allow(non_snake_case)]
use crate::variant_recalibrator_argument_collection::Mode;
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};

pub(crate) fn checkVariationClass(
    vc: &VariantContext,
    allele: Option<&Allele>,
    mode: Mode,
) -> bool {
    match (mode, allele) {
        (Mode::BOTH, _) => true,
        (Mode::SNP, None) => vc.isSNP() || vc.isMNP(),
        (Mode::INDEL, None) => {
            vc.isStructuralIndel() || vc.isIndel() || vc.isMixed() || vc.isSymbolic()
        }
        // Equal-length spanning deletions pass the SNP test here. ApplyVQSR
        // later uses placeholders for them instead of looking up a score.
        (Mode::SNP, Some(alt)) => vc.getReference().length() == alt.length(),
        (Mode::INDEL, Some(alt)) => vc.getReference().length() != alt.length() || alt.isSymbolic(),
    }
}

use crate::{
    annotation_utils_native::formatFourDecimals,
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::isAlleleInList,
    gatk_vcf_constants::{CULPRIT_KEY, NEGATIVE_LABEL_KEY, POSITIVE_LABEL_KEY, VQS_LOD_KEY},
    queryname_sam::exception,
    training_set::TrainingSet,
    tranche::doubleCompare,
    variant_datum::VariantDatum,
    variant_recalibrator_argument_collection::VariantRecalibratorArgumentCollection as Settings,
    variant_recalibrator_engine::ln,
    variant_walker::native::user,
    variant_walker_base_native::{
        internal, writerError, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES as LOOKAHEAD,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::variantcontext::{
        writer::VariantContextWriter, VariantAttribute, VariantContextBuilder,
    },
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr, math},
    util::random::Random,
};

pub(crate) struct VariantDataManager {
    pub data: Vec<VariantDatum>,
    pub annotationKeys: Vec<String>,
    pub trainingSets: Vec<TrainingSet>,
    pub meanVector: Vec<f64>,
    pub varianceVector: Vec<f64>,
}
impl VariantDataManager {
    pub fn new(keys: &[String]) -> Self {
        let mut annotationKeys = Vec::new();
        for key in keys {
            if !annotationKeys.contains(key) {
                annotationKeys.push(key.clone())
            } else if warnEnabled() {
                eprintln!("Ignoring duplicate annotations for recalibration {key}")
            }
        }
        let n = annotationKeys.len();
        Self {
            data: vec![],
            annotationKeys,
            trainingSets: vec![],
            meanVector: vec![0.; n],
            varianceVector: vec![0.; n],
        }
    }

    fn mean(&self, i: usize, training: bool) -> f64 {
        let (mut sum, mut n) = (0., 0);
        for d in &self.data {
            if d.atTrainingSite == training && !d.isNull[i] {
                sum += d.annotations[i];
                n += 1;
            }
        }
        sum / n as f64
    }
    fn standardDeviation(&self, mean: f64, i: usize, training: bool) -> f64 {
        let (mut sum, mut n) = (0., 0);
        for d in &self.data {
            if d.atTrainingSite == training && !d.isNull[i] {
                let x = d.annotations[i] - mean;
                sum += x * x;
                n += 1;
            }
        }
        math::sqrt(sum / n as f64)
    }
    fn calculateSortOrder(&self) -> Vec<usize> {
        let distances: Vec<_> = self
            .meanVector
            .iter()
            .enumerate()
            .map(|(i, &mean)| -(mean - self.mean(i, false)).abs())
            .collect();
        let mut order: Vec<_> = (0..distances.len()).collect();
        order.sort_by(|&a, &b| doubleCompare(distances[a], distances[b]));
        order
    }
    pub fn normalizeData(
        &mut self,
        cfg: &Settings,
        rng: &mut Random,
        predefined: Option<&[usize]>,
    ) -> HtsResult<()> {
        let mut zeroVariance = false;
        for j in 0..self.annotationKeys.len() {
            let (mean, sd) = if predefined.is_some() {
                (self.meanVector[j], self.varianceVector[j])
            } else {
                let mean = self.mean(j, true);
                let sd = self.standardDeviation(mean, j, true);
                if mean.is_nan() {
                    return Err(user(format!("Bad input: Values for {} annotation not detected for ANY training variant in the input callset. VariantAnnotator may be used to add these annotations.",self.annotationKeys[j])));
                }
                zeroVariance |= sd < 1e-5;
                self.meanVector[j] = mean;
                self.varianceVector[j] = sd;
                (mean, sd)
            };
            for d in &mut self.data {
                d.annotations[j] = if d.isNull[j] {
                    0.1 * rng.nextGaussian()
                } else {
                    (d.annotations[j] - mean) / sd
                }
            }
        }
        if zeroVariance {
            return Err(user("Bad input: Found annotations with zero variance. They must be excluded before proceeding."));
        }
        for d in &mut self.data {
            d.failingSTDThreshold = d.annotations.iter().any(|v| v.abs() > cfg.STD_THRESHOLD);
        }
        // Deliberately compare raw training means to normalized non-training
        // means. Equal and NaN keys keep the original annotation order.
        let order = predefined.map_or_else(|| self.calculateSortOrder(), |v| v.to_vec());
        if order.iter().copied().ne(0..order.len()) {
            self.annotationKeys = order
                .iter()
                .map(|&i| self.annotationKeys[i].clone())
                .collect();
            self.meanVector = order.iter().map(|&i| self.meanVector[i]).collect();
            self.varianceVector = order.iter().map(|&i| self.varianceVector[i]).collect();
            let mut values = vec![0.; order.len()];
            let mut nulls = vec![false; order.len()];
            for d in &mut self.data {
                for (j, &i) in order.iter().enumerate() {
                    values[j] = d.annotations[i];
                    nulls[j] = d.isNull[i];
                }
                std::mem::swap(&mut d.annotations, &mut values);
                std::mem::swap(&mut d.isNull, &mut nulls);
            }
        }
        Ok(())
    }

    pub fn getTrainingData(&self, cfg: &Settings, rng: &mut Random) -> HtsResult<Vec<usize>> {
        let mut rows = Vec::new();
        for (i, d) in self.data.iter().enumerate() {
            if d.atTrainingSite && !d.failingSTDThreshold {
                rows.push(i)
            } else if d.failingSTDThreshold && cfg.debugStdevThresholding && warnEnabled() {
                let (r, a) = d
                    .alleles
                    .as_ref()
                    .map(|[r, a]| (r.to_string(), a.to_string()))
                    .unwrap_or(("null".into(), "null".into()));
                eprintln!(
                    "Datum at {}:{}-{} with ref {r} and alt {a} failing std thresholding: {:?}",
                    d.contig, d.start, d.end, d.annotations
                )
            }
        }
        if (rows.len() as i32) < cfg.MIN_NUM_BAD_VARIANTS {
            if warnEnabled() {
                eprintln!("WARNING: Training with very few variant sites! Please check the model reporting PDF to ensure the quality of the model is reliable.")
            }
        } else if (rows.len() as i32) > cfg.MAX_NUM_TRAINING_DATA {
            for i in (2..=rows.len()).rev() {
                let j = rng
                    .nextIntBounded(i as i32)
                    .map_err(|_| internal("Invalid shuffle bound"))?
                    as usize;
                rows.swap(i - 1, j);
            }
            if cfg.MAX_NUM_TRAINING_DATA < 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("fromIndex(0) > toIndex({})", cfg.MAX_NUM_TRAINING_DATA),
                ));
            }
            rows.truncate(cfg.MAX_NUM_TRAINING_DATA as usize);
        }
        Ok(rows)
    }

    pub fn selectWorstVariants(&mut self, cfg: &Settings) -> Vec<usize> {
        let mut rows = Vec::new();
        for (i, d) in self.data.iter_mut().enumerate() {
            if !d.failingSTDThreshold && !d.lod.is_infinite() && d.lod < cfg.BAD_LOD_CUTOFF {
                d.atAntiTrainingSite = true;
                rows.push(i)
            }
        }
        rows
    }

    fn decodeAnnotation(
        key: &str,
        vc: &VariantContext,
        altIndex: Option<usize>,
        cfg: &Settings,
        rng: &mut Random,
    ) -> HtsResult<f64> {
        let mut value = if let Some(index) = altIndex.filter(|_| key.starts_with("AS_")) {
            let items = vc.getAttributeAsList(key);
            match items.get(index) {
                Some(VariantAttribute::String(raw)) => {
                    match double::parseDouble(&JStr::from(raw.as_str())) {
                        Ok(v) => v,
                        Err(_) => return Ok(f64::NAN),
                    }
                }
                Some(_) => {
                    return Err(exception(
                        "java.lang.ClassCastException",
                        "Allele-specific annotation cannot be cast to String",
                    ))
                }
                None => {
                    return Err(exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index: {index}, Size: {}", items.len()),
                    ))
                }
            }
        } else {
            match vc.getAttributeAsDouble(key, f64::NAN) {
                Ok(v) => v,
                Err(e) => {
                    if vc.getAttributeAsList(key).len() > 1 {
                        return Err(internal(e));
                    }
                    return Ok(f64::NAN);
                }
            }
        };
        if value.is_infinite() {
            value = f64::NAN
        }
        let is = |s: &str| key.eq_ignore_ascii_case(s);
        if ((is("HaplotypeScore") || is("FS") || is("AS_FilterStatus") || is("InbreedingCoeff"))
            && value.abs() < 0.01)
            || ((is("SOR") || is("AS_SOR")) && (value - 0.6931472).abs() < 0.01)
        {
            value += 0.01 * rng.nextGaussian();
        } else if is("MQ") {
            let cap = cfg.MQ_CAP as f64;
            let transform = |x: f64| {
                if cap > 0. {
                    ln((x - -0.01) / (cap + 0.01 - x))
                } else {
                    x
                }
            };
            value = transform(value);
            if (value - transform(cap)).abs() < 0.01 {
                value += cfg.MQ_JITTER * rng.nextGaussian()
            }
        } else if is("AS_MQ") {
            value += cfg.MQ_JITTER * rng.nextGaussian()
        }
        Ok(value)
    }

    pub fn decodeAnnotations(
        &self,
        d: &mut VariantDatum,
        vc: &VariantContext,
        altIndex: Option<usize>,
        cfg: &Settings,
        rng: &mut Random,
    ) -> HtsResult<()> {
        d.annotations.reserve(self.annotationKeys.len());
        d.isNull.reserve(self.annotationKeys.len());
        for key in &self.annotationKeys {
            let value = Self::decodeAnnotation(key, vc, altIndex, cfg, rng)?;
            d.annotations.push(value);
            d.isNull.push(value.is_nan());
        }
        Ok(())
    }
    pub fn parseTrainingSets(
        &self,
        d: &mut VariantDatum,
        vc: &VariantContext,
        context: &VariantContext,
        resource: &mut [FeatureDataSource],
        trust: bool,
    ) -> HtsResult<()> {
        d.prior = 2.0;
        for (set, r) in self.trainingSets.iter().zip(resource) {
            for other in r.getValues(
                context.getContig(),
                context.getStart(),
                context.getEnd(),
                LOOKAHEAD,
            )? {
                if other.getStart() != context.getStart() {
                    continue;
                }
                if let Some([reference, alt]) = &d.alleles {
                    if !isAlleleInList(
                        reference,
                        alt,
                        other.getReference(),
                        other.getAlternateAlleles(),
                    )
                    .map_err(|_| {
                        exception(
                            "java.lang.IllegalStateException",
                            format!(
                                "Reference allele mismatch at position {}:{} : ",
                                other.getContig(),
                                other.getStart()
                            ),
                        )
                    })? {
                        continue;
                    }
                }
                let class = if other.isSNP() || other.isMNP() {
                    Mode::SNP
                } else {
                    Mode::INDEL
                };
                if !other.isFiltered()
                    && other.isVariant()
                    && checkVariationClass(vc, None, class)
                    && (trust
                        || !other.hasGenotypes()
                        || other.isPolymorphicInSamples().map_err(internal)?)
                {
                    d.isKnown |= set.isKnown;
                    d.atTruthSite |= set.isTruth;
                    d.atTrainingSite |= set.isTraining;
                    if set.prior.is_nan() || set.prior > d.prior {
                        d.prior = set.prior
                    }
                }
                d.atAntiTrainingSite |= set.isAntiTraining;
            }
        }
        Ok(())
    }
    pub fn dropAggregateData(&mut self) {
        self.data.retain(|d| !d.isAggregate);
    }

    pub fn writeOutRecalibrationTable(
        &mut self,
        writer: &mut dyn VariantContextWriter,
        dict: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<()> {
        let index = |name: &str| dict.map_or(-1, |d| d.getSequenceIndex(name));
        self.data.sort_by(|a, b| {
            let c = if a.contig == b.contig {
                std::cmp::Ordering::Equal
            } else {
                index(&a.contig).cmp(&index(&b.contig))
            };
            c.then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.end.cmp(&b.end))
        });
        let standard = [
            Allele::create("N", true).map_err(internal)?,
            Allele::create("<VQSR>", false).map_err(internal)?,
        ];
        let record = |d: &VariantDatum| {
            let alleles = d.alleles.as_ref().unwrap_or(&standard).to_vec();
            let mut b = VariantContextBuilder::withLocation(
                "VQSR",
                d.contig.as_str(),
                i64::from(d.start),
                i64::from(d.end),
                alleles,
            );
            b.attribute("END", d.end);
            b.attribute(VQS_LOD_KEY, formatFourDecimals(d.lod));
            b.attribute(
                CULPRIT_KEY,
                d.worstAnnotation
                    .map_or("NULL", |i| self.annotationKeys[i].as_str()),
            );
            if d.atTrainingSite {
                b.attribute(POSITIVE_LABEL_KEY, true);
            }
            if d.atAntiTrainingSite {
                b.attribute(NEGATIVE_LABEL_KEY, true);
            }
            b.makeOwned().map_err(internal)
        };
        for d in &self.data {
            if let Err(error) = writer.add(record(d)?) {
                // A failed plot can trigger a retry against the same open writer.
                // Java's TabixIndexCreator reports the Feature, not just its contig.
                let reason = error.to_string();
                if reason == format!("Sequence {} added out sequence of order", d.contig) {
                    return Err(exception("java.lang.IllegalArgumentException",
                        format!("Sequence {} added out sequence of order", record(d)?)));
                }
                if reason.starts_with("Features added out of order:") {
                    return Err(exception("java.lang.IllegalArgumentException", reason));
                }
                return Err(writerError(error));
            }
        }
        Ok(())
    }
}
