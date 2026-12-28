//! GATK 4.7.0.0 GVCFBlockCombiner.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::MIN_DP_FORMAT_KEY,
    gatk_vcf_header_lines::GATKVCFHeaderLines,
    gvcf_block::{boxed, end, genotype, invalid, MAX_GENOTYPE_QUAL},
    gvcf_writer::GVCF_BLOCK,
    hom_ref_block::HomRefBlock,
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JIntArray, JObject, JString},
    JNIEnv,
};
use std::collections::VecDeque;

pub(crate) const MAP: &str =
    "org/broadinstitute/hellbender/relocated/com/google/common/collect/TreeRangeMap";
const RANGE: &str = "org/broadinstitute/hellbender/relocated/com/google/common/collect/Range";

fn format_numbers(env: &mut JNIEnv, fmt: &str, values: &[i32]) -> HtsResult<String> {
    let fmt = env.new_string(fmt)?;
    let args = env.new_object_array(values.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, &n) in values.iter().enumerate() {
        let value = boxed(env, n)?;
        env.set_object_array_element(&args, i as i32, value)?;
    }
    let s = JString::from(
        env.call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&args).into()],
        )?
        .l()?,
    );
    let text: String = env.get_string(&s)?.into();
    Ok(text)
}
pub(crate) fn put(env: &mut JNIEnv, map: &JObject, start: i32, stop: i32) -> HtsResult<()> {
    env.with_local_frame(12,|env|{
        let a=boxed(env,start)?;
        let b=boxed(env,stop)?;
        let mut range=||env.call_static_method(RANGE,"closedOpen","(Ljava/lang/Comparable;Ljava/lang/Comparable;)Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/Range;",&[(&a).into(),(&b).into()])?.l();
        let k=range()?;
        let v=range()?;
        invoke!(env,map,"put","(Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/Range;Ljava/lang/Object;)V",&[(&k).into(),(&v).into()])?;
        Ok(())
    })
}
pub(crate) fn endpoints(env: &mut JNIEnv, range: &JObject) -> HtsResult<(i32, i32)> {
    let a = invoke!(env, range, "lowerEndpoint", "()Ljava/lang/Comparable;", &[])?.l()?;
    let b = invoke!(env, range, "upperEndpoint", "()Ljava/lang/Comparable;", &[])?.l()?;
    Ok((
        invoke!(env, a, "intValue", "()I", &[])?.i()?,
        invoke!(env, b, "intValue", "()I", &[])?.i()?,
    ))
}

// The reference block type selects the three overridable operations. The queue,
// contiguity checks and variant handling stay common to both writers.
pub trait ReferenceBlock: std::ops::Deref<Target = crate::gvcf_block::GVCFBlock> + Sized {
    type Settings;
    fn can_merge(combiner: &BlockCombiner<Self>, env: &mut JNIEnv, g: &JObject) -> HtsResult<bool>;
    fn new_block(
        combiner: &BlockCombiner<Self>,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Self>;
    fn extend(&mut self, env: &mut JNIEnv, pos: i32, stop: i32, g: &JObject) -> HtsResult<()>;
    fn as_variant<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &JObject,
        floor: bool,
    ) -> HtsResult<JObject<'j>>;
}
impl ReferenceBlock for HomRefBlock {
    type Settings = ();
    fn can_merge(c: &BlockCombiner<Self>, env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        c.genotypeCanBeMergedInCurrentBlock(env, g)
    }
    fn new_block(
        c: &BlockCombiner<Self>,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Self> {
        c.createNewBlock(env, vc, g)
    }
    fn extend(&mut self, env: &mut JNIEnv, pos: i32, stop: i32, g: &JObject) -> HtsResult<()> {
        self.add(env, pos, stop, g)
    }
    fn as_variant<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &JObject,
        floor: bool,
    ) -> HtsResult<JObject<'j>> {
        self.toVariantContext(env, sample, floor)
    }
}

pub type GVCFBlockCombiner = BlockCombiner<HomRefBlock>;

// The validated integer bands cover 0..100 without gaps. Scaled somatic
// thresholds need a different domain and retain their original range map.
enum Partitions {
    GQ([(u8, u8); MAX_GENOTYPE_QUAL as usize + 1]),
    Java(GlobalRef),
}
pub struct BlockCombiner<B: ReferenceBlock> {
    pub(crate) settings: B::Settings,
    gqPartitions: Partitions,
    floorBlocks: bool,
    toOutput: VecDeque<GlobalRef>,
    nextAvailableStart: i32,
    contigOfNextAvailableStart: Option<GlobalRef>,
    sampleName: Option<GlobalRef>,
    nonRefAllele: Option<GlobalRef>,
    pub(crate) currentBlock: Option<B>,
}
impl GVCFBlockCombiner {
    pub fn new(env: &mut JNIEnv, partitions: &JObject, floorBlocks: bool) -> HtsResult<Self> {
        let bands = Self::parseBands(
            env,
            partitions,
            |_| Ok([(0u8, 0u8); MAX_GENOTYPE_QUAL as usize + 1]),
            |_, bands, lower, upper| {
                bands[lower as usize..upper as usize].fill((lower as u8, upper as u8));
                Ok(())
            },
        )?;
        Ok(Self::fromPartitions(Partitions::GQ(bands), floorBlocks, ()))
    }
}
impl<B: ReferenceBlock> BlockCombiner<B> {
    pub(crate) fn withPartitions(
        env: &mut JNIEnv,
        map: &JObject,
        floorBlocks: bool,
        settings: B::Settings,
    ) -> HtsResult<Self> {
        Ok(Self::fromPartitions(
            Partitions::Java(env.new_global_ref(map)?),
            floorBlocks,
            settings,
        ))
    }

    fn fromPartitions(gqPartitions: Partitions, floorBlocks: bool, settings: B::Settings) -> Self {
        Self {
            settings,
            gqPartitions,
            floorBlocks,
            toOutput: VecDeque::new(),
            nextAvailableStart: -1,
            contigOfNextAvailableStart: None,
            sampleName: None,
            nonRefAllele: None,
            currentBlock: None,
        }
    }

    pub(crate) fn javaPartitions(&self) -> HtsResult<&JObject<'static>> {
        match &self.gqPartitions {
            Partitions::Java(map) => Ok(map.as_obj()),
            Partitions::GQ(_) => Err(Failure(3, "Expected a Java partition map".into())),
        }
    }
}
impl GVCFBlockCombiner {
    pub fn parsePartitions<'j>(
        env: &mut JNIEnv<'j>,
        partitions: &JObject,
    ) -> HtsResult<JObject<'j>> {
        Self::parseBands(
            env,
            partitions,
            |env| Ok(env.call_static_method(
                MAP,
                "create",
                "()Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/TreeRangeMap;",
                &[],
            )?.l()?),
            |env, map, lower, upper| put(env, map, lower, upper),
        )
    }

    // Preserve the null pre-pass and intValue validation order for both
    // representations. Only the requested representation is materialized.
    fn parseBands<'j, T>(
        env: &mut JNIEnv<'j>,
        partitions: &JObject,
        create: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<T>,
        insert: impl Fn(&mut JNIEnv, &mut T, i32, i32) -> HtsResult<()>,
    ) -> HtsResult<T> {
        if partitions.is_null() {
            return Err(invalid(
                "The collection is null: collection must not be null or empty.",
            ));
        }
        if invoke!(env, partitions, "isEmpty", "()Z", &[])?.z()? {
            return Err(invalid(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let it = invoke!(env, partitions, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let v = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if v.is_null() {
                return Err(invalid("The list of GQ partitions contains a null integer"));
            }
            env.delete_local_ref(v)?;
        }
        let mut map = create(env)?;
        let invalid_band = |line, message: String| {
            let mut err = invalid(message);
            err.2 = Some(
                crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.utils.variant.writers.GVCFBlockCombiner",
                    "parsePartitions",
                    "GVCFBlockCombiner.java",
                    line,
                )
                .native(Failure(err.0, err.1.clone()))
                .1,
            );
            err
        };
        let mut last = 0;
        let it = invoke!(env, partitions, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let n = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let n = env.auto_local(n);
            let v = invoke!(env, &*n, "intValue", "()I", &[])?.i()?;
            if v < 0 {
                return Err(invalid_band(
                    70,
                    "The list of GQ partitions contains a non-positive integer.".into(),
                ));
            }
            if v > MAX_GENOTYPE_QUAL + 1 {
                return Err(invalid_band(72,format_numbers(env,"The value %d in the list of GQ partitions is greater than VCFConstants.MAX_GENOTYPE_QUAL + 1 = %d.",&[v,MAX_GENOTYPE_QUAL+1])?));
            }
            if v < last {
                return Err(invalid_band(74,format_numbers(env,"The list of GQ partitions is out of order. Previous value is %d but the next is %d.",&[last,v])?));
            }
            if v == last {
                return Err(invalid_band(
                    76,
                    format_numbers(
                        env,
                        "The value %d appears more than once in the list of GQ partitions.",
                        &[v],
                    )?,
                ));
            }
            insert(env, &mut map, last, v)?;
            last = v;
        }
        if last <= MAX_GENOTYPE_QUAL {
            insert(env, &mut map, last, MAX_GENOTYPE_QUAL + 1)?;
        }
        Ok(map)
    }
}
impl<B: ReferenceBlock> BlockCombiner<B> {
    pub fn rangeToVCFHeaderLine<'j>(
        env: &mut JNIEnv<'j>,
        range: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let (a, b) = endpoints(env, range)?;
        Self::headerLineForBounds(env, a, b)
    }

    fn headerLineForBounds<'j>(
        env: &mut JNIEnv<'j>,
        a: i32,
        b: i32,
    ) -> HtsResult<JObject<'j>> {
        let key = format_numbers(env, &format!("{GVCF_BLOCK}%d-%d"), &[a, b])?;
        let key = env.new_string(key)?;
        let value = env.new_string(format!("minGQ={a}(inclusive),maxGQ={b}(exclusive)"))?;
        Ok(env.new_object(
            "htsjdk/variant/vcf/VCFHeaderLine",
            "(Ljava/lang/String;Ljava/lang/String;)V",
            &[(&key).into(), (&value).into()],
        )?)
    }
    pub fn addRangesToHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        if header.is_null() {
            return Err(invalid("header cannot be null"));
        }
        let add = |env: &mut JNIEnv, line: &JObject| -> HtsResult<()> {
            invoke!(
                env,
                header,
                "addMetaDataLine",
                "(Lhtsjdk/variant/vcf/VCFHeaderLine;)V",
                &[line.into()]
            )?;
            Ok(())
        };
        let key = env.new_string("END")?;
        let line = env
            .call_static_method(
                "htsjdk/variant/vcf/VCFStandardHeaderLines",
                "getInfoLine",
                "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                &[(&key).into()],
            )?
            .l()?;
        add(env, &line)?;
        let line = GATKVCFHeaderLines::default().getFormatLine(env, MIN_DP_FORMAT_KEY, false)?;
        add(env, &line)?;
        if let Partitions::GQ(bands) = &self.gqPartitions {
            let mut lower = 0;
            while lower < bands.len() {
                let (a, b) = bands[lower];
                env.with_local_frame(24, |env| {
                    let line = Self::headerLineForBounds(env, i32::from(a), i32::from(b))?;
                    add(env, &line)
                })?;
                lower = usize::from(b);
            }
            return Ok(());
        }
        let ranges = invoke!(
            env,
            self.javaPartitions()?,
            "asMapOfRanges",
            "()Ljava/util/Map;",
            &[]
        )?
        .l()?;
        let keys = invoke!(env, ranges, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(24, |env| {
                let range = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let line = Self::rangeToVCFHeaderLine(env, &range)?;
                add(env, &line)
            })?;
        }
        Ok(())
    }
}
impl GVCFBlockCombiner {
    pub fn genotypeCanBeMergedInCurrentBlock(
        &self,
        env: &mut JNIEnv,
        g: &JObject,
    ) -> HtsResult<bool> {
        let Some(block) = self.currentBlock.as_ref() else {
            return Ok(false);
        };
        if !block.withinBounds(
            invoke!(env, g, "getGQ", "()I", &[])?
                .i()?
                .min(MAX_GENOTYPE_QUAL),
        ) || block.getPloidy() != invoke!(env, g, "getPloidy", "()I", &[])?.i()?
        {
            return Ok(false);
        }
        if let Some(pl) = block.getMinPLs() {
            if invoke!(env, g, "hasPL", "()Z", &[])?.z()? {
                let old: &JIntArray = pl.into();
                let n = env.get_array_length(old)?;
                let new = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
                return Ok(n == env.get_array_length(&new)?);
            }
        }
        Ok(true)
    }
    pub fn createNewBlock(
        &self,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<HomRefBlock> {
        let gq = if invoke!(env, g, "hasGQ", "()Z", &[])?.z()? {
            invoke!(env, g, "getGQ", "()I", &[])?
                .i()?
                .min(MAX_GENOTYPE_QUAL)
        } else {
            0
        };
        let bounds = match &self.gqPartitions {
            Partitions::GQ(bands) => bands.get(gq as usize)
                .map(|&(lower, upper)| (i32::from(lower), i32::from(upper))),
            Partitions::Java(map) => {
                let n = boxed(env, gq)?;
                let partition = invoke!(
                    env,
                    map.as_obj(),
                    "get",
                    "(Ljava/lang/Comparable;)Ljava/lang/Object;",
                    &[(&n).into()]
                )?
                .l()?;
                if partition.is_null() {
                    None
                } else {
                    Some(endpoints(env, &partition)?)
                }
            }
        };
        let Some((lo, hi)) = bounds else {
            let gt = text(env, g, "toString")?;
            let record = text(env, vc, "toString")?;
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: GQ {gt} from {record} didn't fit into any partition")));
        };
        let ploidy = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
        HomRefBlock::new(env, vc, lo, hi, ploidy)
    }
}
impl<B: ReferenceBlock> BlockCombiner<B> {
    fn completed(&self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        let Some(block) = &self.currentBlock else {
            return Ok(None);
        };
        let null = JObject::null();
        let name = self.sampleName.as_ref().map_or(&null, GlobalRef::as_obj);
        let vc = block.as_variant(env, name, self.floorBlocks)?;
        Ok(Some(env.new_global_ref(vc)?))
    }
    pub fn addHomRefSite(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Option<GlobalRef>> {
        if self.nextAvailableStart != -1 {
            if invoke!(env, vc, "getStart", "()I", &[])?.i()? <= self.nextAvailableStart {
                let contig = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
                let null = JObject::null();
                let last = self
                    .contigOfNextAvailableStart
                    .as_ref()
                    .map_or(&null, GlobalRef::as_obj);
                if invoke!(
                    env,
                    contig,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[last.into()]
                )?
                .z()?
                    && invoke!(env, vc, "getEnd", "()I", &[])?.i()? <= self.nextAvailableStart
                {
                    return Ok(None);
                }
            }
            self.nextAvailableStart = -1;
            self.contigOfNextAvailableStart = None;
        }
        if B::can_merge(self, env, g)? {
            let pos = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
            let stop = end(env, vc)?;
            self.currentBlock
                .as_mut()
                .expect("mergeable block")
                .extend(env, pos, stop, g)?;
            Ok(None)
        } else {
            let result = self.completed(env)?;
            self.currentBlock = Some(B::new_block(self, env, vc, g)?);
            Ok(result)
        }
    }
    fn emitCurrentBlock(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if let Some(vc) = self.completed(env)? {
            self.toOutput.push_back(vc);
            self.currentBlock = None;
        }
        Ok(())
    }
    pub fn submit(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<()> {
        self.submitWith(env, vc, |base, env, vc, g| base.addHomRefSite(env, vc, g))
    }
    // Reblocking overrides addHomRefSite, including when reached via super.submit.
    pub(crate) fn submitWith(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        add: impl FnOnce(&mut Self, &mut JNIEnv, &JObject, &JObject) -> HtsResult<Option<GlobalRef>>,
    ) -> HtsResult<()> {
        env.with_local_frame(96, |env| {
            crate::utils::nonNull(vc)?;
            if !invoke!(env, vc, "hasGenotypes", "()Z", &[])?.z()? {
                return Err(invalid(
                    "GVCF assumes that the VariantContext has genotypes",
                ));
            }
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            if invoke!(env, &gs, "size", "()I", &[])?.i()? != 1 {
                let gs = invoke!(
                    env,
                    vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[]
                )?
                .l()?;
                let n = invoke!(env, &gs, "size", "()I", &[])?.i()?;
                return Err(invalid(format!(
                    "GVCF assumes that the VariantContext has exactly one genotype but saw {n}"
                )));
            }
            if self.sampleName.is_none() {
                let g = genotype(env, vc)?;
                let name = invoke!(env, g, "getSampleName", "()Ljava/lang/String;", &[])?.l()?;
                if !name.is_null() {
                    self.sampleName = Some(env.new_global_ref(name)?);
                }
            }
            if let Some(block) = &self.currentBlock {
                if !block.isContiguous(env, vc)? {
                    self.emitCurrentBlock(env)?;
                }
            }
            let g = genotype(env, vc)?;
            let hom_ref = invoke!(env, &g, "isHomRef", "()Z", &[])?.z()?
                || (invoke!(env, &g, "isNoCall", "()Z", &[])?.z()?
                    && invoke!(env, &g, "hasPL", "()Z", &[])?.z()?
                    && {
                        let pl = JIntArray::from(invoke!(env, &g, "getPL", "()[I", &[])?.l()?);
                        let mut first = [0];
                        env.get_int_array_region(pl, 0, &mut first)?;
                        first[0] == 0
                    });
            if hom_ref {
                // Resolve HTSJDK's static final field only when first needed.
                // Keep its global handle with the combiner, never the submit frame.
                let nonref = match &self.nonRefAllele {
                    Some(allele) => allele,
                    None => {
                        let allele = env
                            .get_static_field(
                                "htsjdk/variant/variantcontext/Allele",
                                "NON_REF_ALLELE",
                                "Lhtsjdk/variant/variantcontext/Allele;",
                            )?
                            .l()?;
                        self.nonRefAllele.insert(env.new_global_ref(allele)?)
                    }
                };
                if invoke!(
                    env,
                    vc,
                    "hasAlternateAllele",
                    "(Lhtsjdk/variant/variantcontext/Allele;)Z",
                    &[nonref.as_obj().into()]
                )?
                .z()?
                    && invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()?
                {
                    if let Some(done) = add(self, env, vc, &g)? {
                        self.toOutput.push_back(done);
                    }
                    return Ok(());
                }
            }
            self.emitCurrentBlock(env)?;
            self.nextAvailableStart = invoke!(env, vc, "getEnd", "()I", &[])?.i()?;
            let contig = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
            self.contigOfNextAvailableStart = Some(env.new_global_ref(contig)?);
            self.toOutput.push_back(env.new_global_ref(vc)?);
            Ok(())
        })
    }
    pub fn hasFinalizedItems(&self) -> bool {
        !self.toOutput.is_empty()
    }
    pub fn consumeFinalizedItems(&mut self) -> VecDeque<GlobalRef> {
        std::mem::take(&mut self.toOutput)
    }
    pub fn signalEndOfInput(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        env.with_local_frame(64, |env| self.emitCurrentBlock(env))
    }
}

impl<B: ReferenceBlock> crate::push_pull_transformer::PushPullTransformer for BlockCombiner<B> {
    fn submit(&mut self, env: &mut JNIEnv, item: &JObject) -> HtsResult<()> {
        self.submit(env, item)
    }
    fn hasFinalizedItems(&self) -> bool {
        self.hasFinalizedItems()
    }
    fn consumeFinalizedItems(&mut self) -> VecDeque<GlobalRef> {
        self.consumeFinalizedItems()
    }
    fn signalEndOfInput(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.signalEndOfInput(env)
    }
}
