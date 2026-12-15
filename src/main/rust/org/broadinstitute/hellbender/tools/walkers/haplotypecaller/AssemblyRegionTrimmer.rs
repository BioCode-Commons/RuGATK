//! Callable intervals and local assembly padding for GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegion,
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    haplotype_event::{invalid, Event},
    instance_method::invoke,
    reference_context::ReferenceContext,
    reference_types::{Failure, HtsResult},
    simple_interval::{IntervalError, SimpleInterval},
    tandem_repeat,
};
use jni::{objects::GlobalRef, JNIEnv};
use std::rc::Rc;

fn interval(e: IntervalError) -> Failure {
    Failure(3, e.to_string())
}
pub struct AssemblyRegionTrimmer<'a> {
    assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
    sequenceDictionary: Option<GlobalRef>,
}
pub struct Result {
    assemblyRegionPadding: i32,
    originalRegion: Rc<AssemblyRegion>,
    variantSpan: Option<SimpleInterval>,
    paddedSpan: Option<SimpleInterval>,
}
impl Result {
    fn new(
        assemblyRegionPadding: i32,
        originalRegion: Rc<AssemblyRegion>,
        variantSpan: Option<SimpleInterval>,
        paddedSpan: Option<SimpleInterval>,
    ) -> HtsResult<Self> {
        if let (Some(v), Some(p)) = (&variantSpan, &paddedSpan) {
            if !p.contains(Some(v)) {
                return Err(invalid("the padded span must include the variant span"));
            }
        }
        Ok(Self {
            assemblyRegionPadding,
            originalRegion,
            variantSpan,
            paddedSpan,
        })
    }
    pub fn isVariationPresent(&self) -> bool {
        self.variantSpan.is_some()
    }
    pub fn getVariantRegion(&self, env: &mut JNIEnv) -> HtsResult<AssemblyRegion> {
        let variant = self.variantSpan.as_ref().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalStateException: There is no variation present.".into(),
            )
        })?;
        let padded = self
            .paddedSpan
            .as_ref()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        self.getVariantRegionWithSpans(env, variant, padded)
    }
    pub fn getVariantRegionWithSpans(
        &self,
        env: &mut JNIEnv,
        variantSpan: &SimpleInterval,
        paddedSpan: &SimpleInterval,
    ) -> HtsResult<AssemblyRegion> {
        self.originalRegion
            .trimWithPaddedSpan(env, variantSpan, paddedSpan)
    }
    pub fn nonVariantLeftFlankRegion(
        &self,
        env: &mut JNIEnv,
    ) -> HtsResult<Option<Rc<AssemblyRegion>>> {
        let Some(variant) = &self.variantSpan else {
            return Ok(Some(self.originalRegion.clone()));
        };
        let span = self.originalRegion.getSpan();
        if span.getStart() >= variant.getStart() {
            return Ok(None);
        }
        let leftFlank = SimpleInterval::new(
            Some(span.getContig()),
            span.getStart(),
            variant.getStart() - 1,
        )
        .map_err(interval)?;
        Ok(Some(Rc::new(self.originalRegion.trim(
            env,
            &leftFlank,
            self.assemblyRegionPadding,
        )?)))
    }
    pub fn nonVariantRightFlankRegion(
        &self,
        env: &mut JNIEnv,
    ) -> HtsResult<Option<Rc<AssemblyRegion>>> {
        let variant=self.variantSpan.as_ref().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getEnd()\" because \"this.variantSpan\" is null".into()))?;
        let span = self.originalRegion.getSpan();
        if variant.getEnd() >= span.getEnd() {
            return Ok(None);
        }
        let rightFlank =
            SimpleInterval::new(Some(span.getContig()), variant.getEnd() + 1, span.getEnd())
                .map_err(interval)?;
        Ok(Some(Rc::new(self.originalRegion.trim(
            env,
            &rightFlank,
            self.assemblyRegionPadding,
        )?)))
    }
    pub fn originalRegion(&self) -> &AssemblyRegion {
        &self.originalRegion
    }
    pub fn variantSpan(&self) -> Option<&SimpleInterval> {
        self.variantSpan.as_ref()
    }
    pub fn paddedSpan(&self) -> Option<&SimpleInterval> {
        self.paddedSpan.as_ref()
    }
}
impl<'a> AssemblyRegionTrimmer<'a> {
    pub fn new(
        assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
        sequenceDictionary: Option<GlobalRef>,
    ) -> HtsResult<Self> {
        assemblyRegionArgs.validate()?;
        Ok(Self {
            assemblyRegionArgs,
            sequenceDictionary,
        })
    }
    fn noVariation(&self, region: Rc<AssemblyRegion>) -> HtsResult<Result> {
        Result::new(
            self.assemblyRegionArgs.assemblyRegionPadding,
            region,
            None,
            None,
        )
    }
    pub fn trim<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        region: Rc<AssemblyRegion>,
        events: &[Rc<Event>],
        referenceContext: &mut ReferenceContext<'_, 'j>,
    ) -> HtsResult<Result> {
        let args = self.assemblyRegionArgs;
        if args.enableLegacyAssemblyRegionTrimming {
            return self.trimLegacy(env, region, events);
        }
        let span = region.getSpan();
        let mut minStart = i32::MAX;
        let mut maxEnd = i32::MIN;
        let mut within = Vec::new();
        for event in events {
            if event.getContig() == span.getContig()
                && event.getStart() <= span.getEnd()
                && span.getStart() <= event.getEnd()
            {
                minStart = minStart.min(event.getStart());
                maxEnd = maxEnd.max(event.getEnd());
                within.push(event);
            }
        }
        if within.is_empty() {
            return self.noVariation(region);
        }
        let variant = SimpleInterval::new(Some(span.getContig()), minStart, maxEnd)
            .map_err(interval)?
            .intersect(Some(span))
            .map_err(interval)?;
        for event in within {
            let mut padding = args.snpPaddingForGenotyping;
            if event.isIndel(env)? {
                padding = args.indelPaddingForGenotyping;
                if let Some(repeats) =
                    tandem_repeat::getNumTandemRepeatUnitsForEvent(env, referenceContext, event)?
                {
                    let most = repeats.lengths.into_iter().max().unwrap_or(0);
                    let longest = most.wrapping_mul(repeats.repeatUnit.len() as i32);
                    padding = args.strPaddingForGenotyping.wrapping_add(longest);
                }
            }
            minStart = minStart.min(event.getStart().wrapping_sub(padding).max(1));
            maxEnd = maxEnd.max(event.getEnd().wrapping_add(padding));
        }
        let padded = SimpleInterval::new(Some(span.getContig()), minStart, maxEnd)
            .map_err(interval)?
            .intersect(Some(region.getPaddedSpan()))
            .map_err(interval)?;
        Result::new(
            self.assemblyRegionArgs.assemblyRegionPadding,
            region,
            Some(variant),
            Some(padded),
        )
    }
    fn expandWithinContig(
        &self,
        env: &mut JNIEnv,
        span: &SimpleInterval,
        padding: i32,
    ) -> HtsResult<SimpleInterval> {
        env.with_local_frame(8, |env| {
            let dict = self
                .sequenceDictionary
                .as_ref()
                .ok_or_else(|| invalid("Null object is not allowed here."))?;
            let name = env.new_string(span.getContig())?;
            let seq = invoke!(
                env,
                dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&name).into()]
            )?
            .l()?;
            if seq.is_null() {
                return Err(invalid(&format!(
                    "Contig {} not found in provided dictionary",
                    span.getContig()
                )));
            }
            let length = invoke!(env, &seq, "getSequenceLength", "()I", &[])?.i()?;
            span.expandWithinContig(padding, length)
                .map_err(interval)?
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
        })
    }
    pub fn trimLegacy(
        &self,
        env: &mut JNIEnv,
        region: Rc<AssemblyRegion>,
        events: &[Rc<Event>],
    ) -> HtsResult<Result> {
        let mut variant: Option<SimpleInterval> = None;
        let mut foundNonSnp = false;
        for event in events {
            let loc =
                SimpleInterval::new(Some(event.getContig()), event.getStart(), event.getEnd())
                    .map_err(interval)?;
            if region.getSpan().overlaps(Some(&loc)) {
                foundNonSnp |= !event.isSNP();
                variant = Some(match variant {
                    Some(v) => v.spanWith(Some(&loc)).map_err(interval)?,
                    None => loc,
                });
            }
        }
        let Some(variant) = variant else {
            return self.noVariation(region);
        };
        let args = self.assemblyRegionArgs;
        let padding = if foundNonSnp {
            args.indelPaddingForGenotyping
        } else {
            args.snpPaddingForGenotyping
        };
        let max =
            self.expandWithinContig(env, region.getSpan(), args.maxExtensionIntoRegionPadding)?;
        let ideal = self.expandWithinContig(env, &variant, padding)?;
        let finalSpan = max
            .intersect(Some(&ideal))
            .map_err(interval)?
            .mergeWithContiguous(Some(&variant))
            .map_err(interval)?;
        Result::new(
            self.assemblyRegionArgs.assemblyRegionPadding,
            region,
            Some(variant),
            Some(finalSpan),
        )
    }
}
