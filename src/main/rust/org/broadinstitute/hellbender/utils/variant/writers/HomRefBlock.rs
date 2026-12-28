//! GATK 4.7.0.0 HomRefBlock. The first PL array is deliberately updated in place.
#![allow(non_snake_case)]
use crate::{
    gatk_variant_context_utils::calculateGQFromPLs,
    gatk_vcf_constants::{MIN_DP_FORMAT_KEY, PHRED_SCALED_POSTERIORS_KEY},
    gvcf_block::{boxed, genotype, invalid, GVCFBlock, MAX_GENOTYPE_QUAL},
    instance_method::invoke,
    posterior_probabilities_utils::parsePosteriorsIntoPhredSpace,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JIntArray, JObject},
    JNIEnv,
};

pub struct HomRefBlock {
    block: GVCFBlock,
    ploidy: i32,
    minPLs: Option<GlobalRef>,
    minPPs: Option<GlobalRef>,
    minGQ: i32,
}
impl std::ops::Deref for HomRefBlock {
    type Target = GVCFBlock;
    fn deref(&self) -> &Self::Target {
        &self.block
    }
}
// Diploid reference blocks normally have three genotype likelihoods. This
// buffer is per operation: the arrays exposed by getMinPLs and getMinPPs
// remain the source of truth, including after calls into the genotype.
#[derive(Default)]
struct Values {
    inline: [i32; 3],
    overflow: Vec<i32>,
}
impl Values {
    fn read(&mut self, env: &JNIEnv, array: &JIntArray, len: i32) -> HtsResult<&mut [i32]> {
        let len = len as usize;
        let out = if len <= self.inline.len() {
            &mut self.inline[..len]
        } else {
            self.overflow.resize(len, 0);
            self.overflow.as_mut_slice()
        };
        env.get_int_array_region(array, 0, out)?;
        Ok(out)
    }
}
fn update(
    env: &mut JNIEnv,
    slot: &mut Option<GlobalRef>,
    array: JIntArray,
    which: &str,
) -> HtsResult<()> {
    if array.is_null() {
        if which == "PP" && slot.is_some() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot read the array length because \"pps\" is null".into()));
        }
        return Ok(());
    }
    if let Some(original) = slot {
        // The block owns this global handle through the in-place update.
        // Re-read its elements each time, including when both arrays alias.
        let old: &JIntArray = original.as_obj().into();
        let n = env.get_array_length(&array)?;
        let m = env.get_array_length(old)?;
        if n != m {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: trying to merge different {which} array sizes: {n} != {m}")));
        }
        let mut previous = Values::default();
        let mut incoming = Values::default();
        let mins = previous.read(env, old, m)?;
        for (a, &b) in mins.iter_mut().zip(incoming.read(env, &array, n)?.iter()) {
            *a = (*a).min(b);
        }
        env.set_int_array_region(old, 0, mins)?;
    } else {
        *slot = Some(env.new_global_ref(array)?);
    }
    Ok(())
}
impl HomRefBlock {
    pub fn new(
        env: &mut JNIEnv,
        vc: &JObject,
        lower: i32,
        upper: i32,
        defaultPloidy: i32,
    ) -> HtsResult<Self> {
        let block = GVCFBlock::new(env, vc, lower, upper)?;
        if upper > MAX_GENOTYPE_QUAL + 1 {
            return Err(invalid(format!(
                "upperGQBound must be <= {}",
                MAX_GENOTYPE_QUAL + 1
            )));
        }
        if lower > upper {
            return Err(invalid(format!(
                "bad lowerGQBound {lower} as it's >= upperGQBound {upper}"
            )));
        }
        let ploidy = invoke!(env, vc, "getMaxPloidy", "(I)I", &[defaultPloidy.into()])?.i()?;
        let g = genotype(env, vc)?;
        let mut result = Self {
            block,
            ploidy,
            minPLs: None,
            minPPs: None,
            minGQ: -1,
        };
        if invoke!(env, &g, "hasPL", "()Z", &[])?.z()? {
            let pl = invoke!(env, &g, "getPL", "()[I", &[])?.l()?;
            update(env, &mut result.minPLs, pl.into(), "PL")?;
        }
        result.update_pp_gq(env, &g, true)?;
        Ok(result)
    }
    fn update_pp_gq(&mut self, env: &mut JNIEnv, g: &JObject, initial: bool) -> HtsResult<()> {
        let key = env.new_string(PHRED_SCALED_POSTERIORS_KEY)?;
        if invoke!(
            env,
            g,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&key).into()]
        )?
        .z()?
        {
            let pp = parsePosteriorsIntoPhredSpace(env, g)?;
            update(env, &mut self.minPPs, pp, "PP")?;
        }
        if let Some(array) = self.minPPs.as_ref().or(self.minPLs.as_ref()) {
            let array: &JIntArray = array.as_obj().into();
            let len = env.get_array_length(array)?;
            self.minGQ = calculateGQFromPLs(Values::default().read(env, array, len)?)?;
        } else if !initial || invoke!(env, g, "hasGQ", "()Z", &[])?.z()? {
            let gq = invoke!(env, g, "getGQ", "()I", &[])?.i()?;
            self.minGQ = if self.minGQ == -1 {
                gq
            } else {
                self.minGQ.min(gq)
            };
        }
        Ok(())
    }
    pub fn add_at(&mut self, env: &mut JNIEnv, pos: i32, g: &JObject) -> HtsResult<()> {
        self.add(env, pos, pos, g)
    }
    pub fn add(&mut self, env: &mut JNIEnv, pos: i32, newEnd: i32, g: &JObject) -> HtsResult<()> {
        if g.is_null() {
            return Err(invalid("genotype cannot be null"));
        }
        let next = self.end.wrapping_add(1);
        if pos > next {
            return Err(invalid(format!(
                "adding genotype at pos {pos} isn't contiguous with previous end {}",
                self.end
            )));
        }
        if pos < next {
            return Err(invalid(format!(
                "adding genotype at pos {pos} overlaps previous end {}",
                self.end
            )));
        }
        if invoke!(env, g, "getPloidy", "()I", &[])?.i()? != self.ploidy {
            let p = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
            return Err(invalid(format!(
                "cannot add a genotype with a different ploidy: {p} != {}",
                self.ploidy
            )));
        }
        if !self.withinBounds(
            invoke!(env, g, "getGQ", "()I", &[])?
                .i()?
                .min(MAX_GENOTYPE_QUAL),
        ) {
            let gq = invoke!(env, g, "getGQ", "()I", &[])?.i()?;
            return Err(invalid(format!(
                "cannot add a genotype with GQ={gq} because it's not within bounds [{},{})",
                self.getGQLowerBound(),
                self.getGQUpperBound()
            )));
        }
        let pl = invoke!(env, g, "getPL", "()[I", &[])?.l()?;
        update(env, &mut self.minPLs, pl.into(), "PL")?;
        self.update_pp_gq(env, g, false)?;
        self.block.end = newEnd;
        self.block.record_depth(env, g)
    }
    pub fn createHomRefGenotype<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &JObject,
        floorBlocks: bool,
    ) -> HtsResult<JObject<'j>> {
        let copies = env
            .call_static_method(
                "java/util/Collections",
                "nCopies",
                "(ILjava/lang/Object;)Ljava/util/List;",
                &[self.ploidy.into(), self.getRef().into()],
            )?
            .l()?;
        let b = env.new_object(
            "htsjdk/variant/variantcontext/GenotypeBuilder",
            "(Ljava/lang/String;Ljava/util/List;)V",
            &[name.into(), (&copies).into()],
        )?;
        invoke!(
            env,
            &b,
            "noAD",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[]
        )?;
        invoke!(
            env,
            &b,
            "noPL",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[]
        )?;
        invoke!(
            env,
            &b,
            "noAttributes",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[]
        )?;
        if !floorBlocks {
            if let Some(pl) = self.getMinPLs() {
                invoke!(
                    env,
                    &b,
                    "PL",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[pl.into()]
                )?;
            }
        }
        let gq = if floorBlocks {
            self.getGQLowerBound()
        } else {
            self.minGQ
        };
        invoke!(
            env,
            &b,
            "GQ",
            "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[gq.into()]
        )?;
        if !self.DPs.is_empty() {
            if !floorBlocks {
                let key = env.new_string(MIN_DP_FORMAT_KEY)?;
                let min = boxed(env, self.getMinDP()?)?;
                invoke!(env,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&min).into()])?;
            }
            let dp = self.getMedianDP(env)?;
            invoke!(
                env,
                &b,
                "DP",
                "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[dp.into()]
            )?;
        }
        if let Some(pp) = self.getMinPPs() {
            let key = env.new_string(PHRED_SCALED_POSTERIORS_KEY)?;
            let list = env
                .call_static_method(
                    "org/broadinstitute/hellbender/relocated/com/google/common/primitives/Ints",
                    "asList",
                    "([I)Ljava/util/List;",
                    &[pp.into()],
                )?
                .l()?;
            invoke!(env,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&list).into()])?;
        }
        Ok(invoke!(
            env,
            &b,
            "make",
            "()Lhtsjdk/variant/variantcontext/Genotype;",
            &[]
        )?
        .l()?)
    }
    pub fn toVariantContext<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &JObject,
        floorBlocks: bool,
    ) -> HtsResult<JObject<'j>> {
        self.block
            .toVariantContext(env, |env| self.createHomRefGenotype(env, name, floorBlocks))
    }
    pub fn getMinPLs(&self) -> Option<&JObject<'static>> {
        self.minPLs.as_ref().map(GlobalRef::as_obj)
    }
    pub fn getMinPPs(&self) -> Option<&JObject<'static>> {
        self.minPPs.as_ref().map(GlobalRef::as_obj)
    }
    pub fn getPloidy(&self) -> i32 {
        self.ploidy
    }
    pub fn getMinGQ(&self) -> i32 {
        self.minGQ
    }
}
