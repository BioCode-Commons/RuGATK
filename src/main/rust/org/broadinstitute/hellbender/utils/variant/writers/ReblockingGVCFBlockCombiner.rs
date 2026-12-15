//! Overlap-aware buffering for GATK ReblockGVCF.
#![allow(non_snake_case)]
use crate::{
    cached_reference::CachingIndexedFastaSequenceFile,
    gatk_exception::GATKException,
    gvcf_block::{boxed, genotype},
    gvcf_block_combiner::GVCFBlockCombiner,
    gvcf_writer::HeaderCombiner,
    instance_method::invoke,
    java_stack_trace::Site,
    push_pull_transformer::PushPullTransformer,
    reblocking_options::ReblockingOptions,
    reference_types::{exception_if, text, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JIntArray, JObject},
    JNIEnv,
};
use std::collections::VecDeque;

const OWNER: &str =
    "org.broadinstitute.hellbender.utils.variant.writers.ReblockingGVCFBlockCombiner";
const VCB: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
const GB: &str = "htsjdk/variant/variantcontext/GenotypeBuilder";

pub struct ReblockingGVCFBlockCombiner<'r> {
    base: GVCFBlockCombiner,
    homRefBlockBuffer: Vec<BufferedBlock>,
    pub(crate) referenceReader: &'r mut CachingIndexedFastaSequenceFile,
    vcfOutputEnd: i32,
    bufferEnd: i32,
    options: ReblockingOptions,
    currentContig: Option<String>,
}

// Only this module mutates buffered builders. Keep their current sort key and
// endpoint alongside them to avoid JNI calls in the quadratic overlap scan.
struct BufferedBlock {
    builder: GlobalRef,
    start: i32,
    stop: i32,
}
impl BufferedBlock {
    fn new(env: &mut JNIEnv, b: &JObject) -> HtsResult<Self> {
        Ok(Self {
            builder: env.new_global_ref(b)?,
            start: invoke!(env, b, "getStart", "()J", &[])?.j()? as i32,
            stop: invoke!(env, b, "getStop", "()J", &[])?.j()? as i32,
        })
    }
}
pub(crate) fn vcBuilder<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env.new_object(
        VCB,
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )?)
}
pub(crate) fn genotypeBuilder<'j>(env: &mut JNIEnv<'j>, g: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env.new_object(
        GB,
        "(Lhtsjdk/variant/variantcontext/Genotype;)V",
        &[g.into()],
    )?)
}
pub(crate) fn make<'j>(env: &mut JNIEnv<'j>, b: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        b,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}
pub(crate) fn makeGT<'j>(env: &mut JNIEnv<'j>, b: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        b,
        "make",
        "()Lhtsjdk/variant/variantcontext/Genotype;",
        &[]
    )?
    .l()?)
}
fn firstIsZero(env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
    let pl = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
    let mut first = [0];
    env.get_int_array_region(&pl, 0, &mut first)?;
    Ok(first[0] == 0)
}
fn isHomRef(env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
    Ok(
        (invoke!(env, g, "hasPL", "()Z", &[])?.z()? && firstIsZero(env, g)?)
            || (!invoke!(env, g, "hasPL", "()Z", &[])?.z()?
                && (invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
                    || invoke!(env, g, "isNoCall", "()Z", &[])?.z()?)),
    )
}
fn state(message: String) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}
fn setEnd(env: &mut JNIEnv, b: &JObject, n: i32) -> HtsResult<()> {
    let k = env.new_string("END")?;
    let v = boxed(env, n)?;
    invoke!(env,b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&k).into(),(&v).into()])?;
    Ok(())
}
fn stop(env: &mut JNIEnv, b: &JObject, n: i32) -> HtsResult<()> {
    invoke!(
        env,
        b,
        "stop",
        "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[i64::from(n).into()]
    )?;
    Ok(())
}

impl<'r> ReblockingGVCFBlockCombiner<'r> {
    pub fn new(
        env: &mut JNIEnv,
        gqPartitions: &JObject,
        floorBlocks: bool,
        referenceReader: &'r mut CachingIndexedFastaSequenceFile,
        options: ReblockingOptions,
    ) -> HtsResult<Self> {
        Ok(Self {
            base: GVCFBlockCombiner::new(env, gqPartitions, floorBlocks)?,
            homRefBlockBuffer: Vec::with_capacity(10),
            referenceReader,
            options,
            vcfOutputEnd: 0,
            bufferEnd: 0,
            currentContig: None,
        })
    }
    fn superSubmit(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<()> {
        let options = self.options;
        self.base.submitWith(env, vc, |base, env, v, g| {
            Self::addHomRefSite(base, options, env, v, g)
        })
    }
    fn addHomRefSite(
        base: &mut GVCFBlockCombiner,
        options: ReblockingOptions,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Option<GlobalRef>> {
        let gt = genotype(env, vc)?;
        let b = vcBuilder(env, vc)?;
        if options.getDropLowQualsOpt()
            && (!invoke!(env, &gt, "hasGQ", "()Z", &[])?.z()?
                || f64::from(invoke!(env, &gt, "getGQ", "()I", &[])?.i()?)
                    < options.getRgqThresholdOpt()
                || invoke!(env, &gt, "getGQ", "()I", &[])?.i()? == 0)
        {
            return Ok(None);
        }
        if isHomRef(env, g)? {
            if !invoke!(env, &gt, "hasPL", "()Z", &[])?.z()? {
                let hasGQ = invoke!(env, &gt, "hasGQ", "()Z", &[])?.z()?;
                let gq = if hasGQ {
                    let sample = text(env, &gt, "getSampleName")?;
                    let contig = text(env, vc, "getContig")?;
                    let pos = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
                    crate::logging_utils::log(env,OWNER,"warn",&format!("PL is missing for hom ref genotype at at least one position for sample {sample}: {contig}:{pos}.  Using GQ to determine quality."))?;
                    invoke!(env, &gt, "getGQ", "()I", &[])?.i()?
                } else {
                    let contig = text(env, vc, "getContig")?;
                    let pos = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
                    let sample = text(env, &gt, "getSampleName")?;
                    let msg=format!("Homozygous reference genotypes must contain GQ or PL. Both are missing for hom ref genotype at {contig}:{pos} for sample {sample}.");
                    if !options.getAllowMissingHomRefDataOpt() {
                        return Err(Failure(2, format!("Bad input: {msg}")).with_java_trace(
                            "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                            &[Site::new(
                                OWNER,
                                "addHomRefSite",
                                "ReblockingGVCFBlockCombiner.java",
                                80,
                            )],
                        ));
                    }
                    crate::logging_utils::log(env, OWNER, "warn", &msg)?;
                    0
                };
                let gb = genotypeBuilder(env, &gt)?;
                invoke!(
                    env,
                    &gb,
                    "GQ",
                    "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[gq.into()]
                )?;
                if !hasGQ {
                    let pl = env.new_int_array(3)?;
                    invoke!(
                        env,
                        &gb,
                        "PL",
                        "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&pl).into()]
                    )?;
                }
                let gt = makeGT(env, &gb)?;
                let a = env.new_object_array(1, "htsjdk/variant/variantcontext/Genotype", &gt)?;
                invoke!(env,&b,"genotypes","([Lhtsjdk/variant/variantcontext/Genotype;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&a).into()])?;
                let v = make(env, &b)?;
                let gt = makeGT(env, &gb)?;
                return base.addHomRefSite(env, &v, &gt);
            }
        } else if invoke!(env, &gt, "isCalled", "()Z", &[])?.z()?
            || !invoke!(env, &gt, "hasPL", "()Z", &[])?.z()?
            || !firstIsZero(env, &gt)?
        {
            return Ok(None);
        }
        let v = make(env, &b)?;
        base.addHomRefSite(env, &v, &gt)
    }
    pub fn submit(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<()> {
        if vc.is_null() {
            return Ok(());
        }
        env.with_local_frame(64,|env|{
 let start=invoke!(env,vc,"getStart","()I",&[])?.i()?;
 let end=invoke!(env,vc,"getEnd","()I",&[])?.i()?;
 if start>end{return Err(state(format!("Input variant context at position {}:{start} has negative length: start={start} end={end}",self.getCurrentContig().unwrap_or("null"))))}
 let contig=text(env,vc,"getContig")?;
 if self.currentContig.is_none(){self.currentContig=Some(contig)}
 else if self.getCurrentContig()!=Some(&contig){self.flushRefBlockBuffer(env)?;self.currentContig=Some(contig);self.vcfOutputEnd=0}
 let new=vcBuilder(env,vc)?;
 let g=genotype(env,vc)?;
 let hom=isHomRef(env,&g)?;
 if hom && start<=self.vcfOutputEnd{
 if end<=self.vcfOutputEnd{return Ok(())}
 Self::moveBuilderStart(env,&new,self.vcfOutputEnd.wrapping_add(1),self.referenceReader)?;
 }
 let mut completed=Vec::new();
 let mut tails=Vec::new();
 for i in 0..self.homRefBlockBuffer.len(){
 let bs=self.homRefBlockBuffer[i].start;
 if bs>end{
 if !hom{self.superSubmit(env,vc)?;self.vcfOutputEnd=self.vcfOutputEnd.max(end)}
 else{self.homRefBlockBuffer.push(BufferedBlock::new(env,&new)?);}
 self.removeCompleted(completed);
 self.appendTails(tails);
 return Ok(())
 }
 let mut be=self.homRefBlockBuffer[i].stop;
 if be>=start {
 let remove;
 (be,remove)=env.with_local_frame(32,|env|self.trimBlockToVariant(env,start,end,&mut tails,i))?;
 if remove{completed.push(i)}
 }
 if bs<start && !hom{
 self.submitBuilder(env,i)?;
 self.vcfOutputEnd=be;
 completed.push(i)
 }
 }
 self.removeCompleted(completed);
 if hom{
 if crate::reblock_gvcf::isHomRefBlock(env,vc)? && invoke!(env,&new,"getStart","()J",&[])?.j()? <i64::from(self.vcfOutputEnd){
 return Err(state(format!("Reference positions added to buffer should not overlap positions already output to VCF. {start} overlaps position {}:{} already emitted.",self.getCurrentContig().unwrap_or("null"),self.vcfOutputEnd)))
 }
 let block=BufferedBlock::new(env,&new)?;
 self.bufferEnd=self.bufferEnd.max(block.stop);
 self.homRefBlockBuffer.push(block);
 }else if self.bufferEnd>=end || self.isBufferEmpty(){
 self.superSubmit(env,vc)?;
 self.vcfOutputEnd=self.vcfOutputEnd.max(end);
 }
 self.appendTails(tails);
 Ok(())
 })
    }
    fn removeCompleted(&mut self, completed: Vec<usize>) {
        if completed.is_empty() {
            return;
        }
        let mut indices = completed.into_iter().peekable();
        let mut i = 0;
        self.homRefBlockBuffer.retain(|_| {
            let keep = indices.next_if_eq(&i).is_none();
            i += 1;
            keep
        });
    }
    fn appendTails(&mut self, tails: Vec<BufferedBlock>) {
        self.homRefBlockBuffer.extend(tails);
        self.homRefBlockBuffer.sort_by_key(|b| b.start);
    }
    fn trimBlockToVariant(
        &mut self,
        env: &mut JNIEnv,
        start: i32,
        end: i32,
        tails: &mut Vec<BufferedBlock>,
        index: usize,
    ) -> HtsResult<(i32, bool)> {
        let block = &mut self.homRefBlockBuffer[index];
        let b = block.builder.as_obj();
        let bs = block.start;
        let mut be = block.stop;
        let mut remove = false;
        if be > end && bs < start {
            let tail = env.new_object(
                VCB,
                "(Lhtsjdk/variant/variantcontext/VariantContextBuilder;)V",
                &[b.into()],
            )?;
            Self::moveBuilderStart(env, &tail, end.wrapping_add(1), self.referenceReader)?;
            tails.push(BufferedBlock::new(env, &tail)?);
            be = start.wrapping_sub(1);
            stop(env, b, be)?;
            block.stop = be;
            setEnd(env, b, be)?;
        }
        if bs < start {
            setEnd(env, b, start.wrapping_sub(1))?;
            stop(env, b, start.wrapping_sub(1))?;
            block.stop = start.wrapping_sub(1);
        } else {
            // Both intervals are on currentContig. Preserve SimpleInterval validation
            // before testing containment, even for a fully covered reference block.
            SimpleInterval::new(self.currentContig.as_deref(), bs, be)
                .map_err(|e| Failure(3, e.to_string()))?;
            if end >= be {
                remove = true
            } else {
                let next = end.wrapping_add(1);
                if be < next {
                    return Err(GATKException::ShouldNeverReachHereException(Some(format!(
                        "ref block end overlaps variant end; current builder: {bs} to {be}"
                    )))
                    .into_failure());
                }
                Self::moveBuilderStart(env, b, next, self.referenceReader)?;
                block.start = next;
            }
        }
        if block.start > block.stop {
            return Err(GATKException::ShouldNeverReachHereException(Some(format!(
                "builder start follows stop; current builder: {} to {}",
                block.start, block.stop
            )))
            .into_failure());
        }
        Ok((be, remove))
    }
    fn submitBuilder(&mut self, env: &mut JNIEnv, index: usize) -> HtsResult<()> {
        env.with_local_frame(12, |env| {
            let vc = make(env, self.homRefBlockBuffer[index].builder.as_obj())?;
            self.superSubmit(env, &vc)
        })
    }
    fn flushRefBlockBuffer(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        for i in 0..self.homRefBlockBuffer.len() {
            if let Err(e) = self.submitBuilder(env, i) {
                let cause = exception_if(env, "java/lang/Exception")?;
                if env.exception_check()? {
                    return Err(e);
                }
                let block = &self.homRefBlockBuffer[i];
                let contig = text(env, block.builder.as_obj(), "getContig")?;
                let wrapper = GATKException::new(format!(
                    "builder threw an exception at {contig}:{}",
                    block.start
                ));
                let site = Site::new(
                    OWNER,
                    "flushRefBlockBuffer",
                    "ReblockingGVCFBlockCombiner.java",
                    229,
                );
                if let Some(t) = cause {
                    return Err(wrapper.raise(env, &t, site)?);
                }
                let mut failure = site.native(wrapper.into_failure());
                failure.1.push_str("\nCaused by: ");
                failure.1.push_str(e.2.as_deref().unwrap_or(&e.1));
                return Err(failure);
            }
            self.vcfOutputEnd = self.homRefBlockBuffer[i].stop;
        }
        self.homRefBlockBuffer.clear();
        self.bufferEnd = 0;
        Ok(())
    }
    pub fn moveBuilderStart(
        env: &mut JNIEnv,
        builder: &JObject,
        newStart: i32,
        referenceReader: &mut CachingIndexedFastaSequenceFile,
    ) -> HtsResult<()> {
        env.with_local_frame(48, |env| {
            let contig = invoke!(env, builder, "getContig", "()Ljava/lang/String;", &[])?.l()?;
            let bases = crate::reference_utils::getRefBaseAtPosition(
                env,
                referenceReader,
                &contig,
                newStart,
            )?;
            let allele = env
                .call_static_method(
                    "htsjdk/variant/variantcontext/Allele",
                    "create",
                    "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
                    &[(&bases).into(), true.into()],
                )?
                .l()?;
            let genotypes = env.new_object("java/util/ArrayList", "()V", &[])?;
            let old = invoke!(
                env,
                builder,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let it = invoke!(env, old, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    let gb = genotypeBuilder(env, &g)?;
                    let alleles = updatedAlleles(env, &g, &allele)?;
                    invoke!(
                        env,
                        &gb,
                        "alleles",
                        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&alleles).into()]
                    )?;
                    let gt = makeGT(env, &gb)?;
                    invoke!(
                        env,
                        &genotypes,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&gt).into()]
                    )?;
                    Ok(())
                })?;
            }
            let alleles = updatedAlleles(env, builder, &allele)?;
            invoke!(
                env,
                builder,
                "start",
                "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[i64::from(newStart).into()]
            )?;
            invoke!(
                env,
                builder,
                "alleles",
                "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&alleles).into()]
            )?;
            invoke!(
                env,
                builder,
                "genotypes",
                "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&genotypes).into()]
            )?;
            Ok(())
        })
    }
    pub fn getVcfOutputEnd(&self) -> i32 {
        self.vcfOutputEnd
    }
    pub fn getCurrentContig(&self) -> Option<&str> {
        self.currentContig.as_deref()
    }
    pub fn getBufferEnd(&self) -> i32 {
        self.bufferEnd
    }
    pub fn isBufferEmpty(&self) -> bool {
        self.homRefBlockBuffer.is_empty()
    }
    pub fn getBufferStart(&self) -> i32 {
        self.homRefBlockBuffer.first().map_or(0, |b| b.start)
    }
    pub fn hasFinalizedItems(&self) -> bool {
        self.base.hasFinalizedItems()
    }
    pub fn consumeFinalizedItems(&mut self) -> VecDeque<GlobalRef> {
        self.base.consumeFinalizedItems()
    }
    pub fn signalEndOfInput(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.flushRefBlockBuffer(env)?;
        self.base.signalEndOfInput(env)
    }
}
fn updatedAlleles<'j>(
    env: &mut JNIEnv<'j>,
    source: &JObject,
    newRef: &JObject,
) -> HtsResult<JObject<'j>> {
    let old = invoke!(env, source, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let it = invoke!(env, old, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let a=env.auto_local(a);
        let allele = if invoke!(env, &*a, "isReference", "()Z", &[])?.z()? {
            newRef
        } else {
            &*a
        };
        invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[allele.into()])?;
    }
    Ok(list)
}
impl HeaderCombiner for ReblockingGVCFBlockCombiner<'_> {
    fn addRangesToHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.base.addRangesToHeader(env, header)
    }
}
impl PushPullTransformer for ReblockingGVCFBlockCombiner<'_> {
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
