//! Hold reference blocks until a variant fixes the order of overlapping calls.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    gvcf_block_combiner_native::{genotype, GVCFBlockCombiner},
    queryname_sam::exception,
    reblock_gvcf::isHomRefBlock,
    reblocking_options::ReblockingOptions,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantContext, VariantContextBuilder as Builder,
};

const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
const UNREACHABLE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";

pub(crate) struct ReblockingGVCFBlockCombiner {
    pub(crate) base: GVCFBlockCombiner,
    homRefBlockBuffer: Vec<Builder>,
    vcfOutputEnd: i32,
    bufferEnd: i32,
    currentContig: Option<String>,
    options: ReblockingOptions,
}

impl ReblockingGVCFBlockCombiner {
    pub(crate) fn new(
        gqPartitions: &[i32],
        floorBlocks: bool,
        options: ReblockingOptions,
    ) -> Result<Self, String> {
        Ok(Self {
            base: GVCFBlockCombiner::withPartitions(gqPartitions, floorBlocks)?,
            homRefBlockBuffer: Vec::with_capacity(10),
            vcfOutputEnd: 0,
            bufferEnd: 0,
            currentContig: None,
            options,
        })
    }

    fn addHomRefSite(
        base: &mut GVCFBlockCombiner,
        vc: VariantContext,
        options: ReblockingOptions,
    ) -> HtsResult<Option<VariantContext>> {
        let g = genotype(&vc)?;
        if options.getDropLowQualsOpt()
            && (!g.hasGQ() || f64::from(g.getGQ()) < options.getRgqThresholdOpt() || g.getGQ() == 0)
        {
            return Ok(None);
        }
        // A no-call with PL[0] == 0 is already covered by isHomRef.
        if !Self::isHomRef(g)? {
            return Ok(None);
        }
        if g.hasPL() {
            return base.addHomRefSite(vc);
        }
        let sample = g.getSampleName().unwrap_or("null");
        let contig = vc.getContig();
        let start = vc.getStart();
        if g.hasGQ() {
            if warnEnabled() {
                eprintln!("WARN ReblockingGVCFBlockCombiner - PL is missing for hom ref genotype at at least one position for sample {sample}: {contig}:{start}.  Using GQ to determine quality.");
            }
            return base.addHomRefSite(vc);
        }
        let message = format!("Homozygous reference genotypes must contain GQ or PL. Both are missing for hom ref genotype at {contig}:{start} for sample {sample}.");
        if !options.getAllowMissingHomRefDataOpt() {
            return Err(Failure(2, format!("Bad input: {message}")));
        }
        if warnEnabled() {
            eprintln!("WARN ReblockingGVCFBlockCombiner - {message}");
        }
        let mut gb = GenotypeBuilder::fromGenotype(g);
        gb.GQ(0).PL(vec![0, 0, 0]);
        let mut builder = Builder::fromOwnedVariant(vc);
        builder.genotypeList([gb.into_genotype()]);
        base.addHomRefSite(builder.makeOwned().map_err(internal)?)
    }

    fn submitBase(
        base: &mut GVCFBlockCombiner,
        options: ReblockingOptions,
        vc: VariantContext,
    ) -> HtsResult<()> {
        base.submitWithHomRef(vc, |base, vc| Self::addHomRefSite(base, vc, options))
    }

    // PLs take precedence over GT in the reblocking buffer. The inherited
    // GVCFBlockCombiner applies its own GT-based test during actual emission.
    fn isHomRef(g: &Genotype) -> HtsResult<bool> {
        match g.getPL() {
            Some(pl) => pl.first().map(|&n| n == 0).ok_or_else(|| {
                exception("java.lang.ArrayIndexOutOfBoundsException", "Index 0 out of bounds for length 0")
            }),
            None => Ok(g.isHomRef() || g.isNoCall()),
        }
    }

    pub(crate) fn moveBuilderStart(
        builder: &mut Builder,
        newStart: i32,
        reference: &mut ReferenceContext,
    ) -> HtsResult<()> {
        let contig = builder.getContig().ok_or_else(|| internal("missing contig"))?;
        let base = reference.getRefBaseAtPosition(contig, newStart)?;
        let newRef = Allele::createByte(base, true).map_err(internal)?;
        let replace = |a: &Allele| if a.isReference() { newRef.clone() } else { a.clone() };
        let mut genotypes = Vec::new();
        let old = builder.getGenotypes().ok_or_else(|| internal("missing genotypes"))?;
        for g in old.iterator().map_err(internal)? {
            let mut gb = GenotypeBuilder::fromGenotype(g);
            gb.alleles(g.getAlleles().iter().map(replace).collect::<Vec<_>>());
            genotypes.push(gb.into_genotype());
        }
        let mut alleles = builder.getAlleles().map_err(internal)?;
        for allele in &mut alleles {
            if allele.isReference() {
                *allele = newRef.clone();
            }
        }
        builder.start(i64::from(newStart)).alleles(alleles).genotypeList(genotypes);
        Ok(())
    }

    pub(crate) fn submit(
        &mut self,
        vc: VariantContext,
        reference: &mut ReferenceContext,
    ) -> HtsResult<()> {
        let (start, end) = (vc.getStart(), vc.getEnd());
        if start > end {
            let contig = self.getCurrentContig().unwrap_or("null");
            return Err(exception("java.lang.IllegalStateException", format!(
                "Input variant context at position {contig}:{start} has negative length: start={start} end={end}"
            )));
        }
        if self.getCurrentContig() != Some(vc.getContig()) {
            if self.currentContig.is_some() {
                self.flushRefBlockBuffer()?;
                self.vcfOutputEnd = 0;
            }
            self.currentContig = Some(vc.getContig().to_owned());
        }

        enum Incoming {
            Reference(Builder, bool),
            Variant(VariantContext),
        }
        let hom = Self::isHomRef(genotype(&vc)?)?;
        let incoming = if hom {
            if end <= self.vcfOutputEnd {
                return Ok(());
            }
            let isBlock = isHomRefBlock(&vc);
            let mut builder = Builder::fromOwnedVariant(vc);
            if start <= self.vcfOutputEnd {
                Self::moveBuilderStart(&mut builder, self.vcfOutputEnd.wrapping_add(1), reference)?;
            }
            // bufferEnd is an upper bound even after trimming. Consecutive
            // reference blocks can be appended without rescanning the prefix.
            if start > self.bufferEnd {
                self.homRefBlockBuffer.push(builder);
                self.bufferEnd = end;
                return Ok(());
            }
            Incoming::Reference(builder, isBlock)
        } else {
            Incoming::Variant(vc)
        };

        let mut completed = Vec::new();
        let mut tails = Vec::new();
        let mut beforeNextBlock = false;
        for (i, builder) in self.homRefBlockBuffer.iter_mut().enumerate() {
            let blockStart = builder.getStart() as i32;
            if blockStart > end {
                beforeNextBlock = true;
                break;
            }
            let mut blockEnd = builder.getStop() as i32;
            if blockEnd >= start {
                let remove;
                (blockEnd, remove) = Self::trimBlockToVariant(
                    builder, start, end, &mut tails, reference,
                )?;
                if remove {
                    completed.push(i);
                }
            }
            if blockStart < start && !hom {
                Self::submitBase(&mut self.base, self.options, builder.make().map_err(internal)?)?;
                self.vcfOutputEnd = blockEnd;
                completed.push(i);
            }
        }

        // The early-return branch submits before removing completed blocks.
        // A failure must leave the same blocks for the final close.
        if !beforeNextBlock {
            self.removeCompleted(&completed);
        }
        match incoming {
            Incoming::Reference(builder, isBlock) => {
                if !beforeNextBlock {
                    if isBlock && builder.getStart() < i64::from(self.vcfOutputEnd) {
                        let contig = self.getCurrentContig().unwrap_or("null");
                        return Err(exception("java.lang.IllegalStateException", format!(
                            "Reference positions added to buffer should not overlap positions already output to VCF. {start} overlaps position {contig}:{} already emitted.", self.vcfOutputEnd
                        )));
                    }
                    self.bufferEnd = self.bufferEnd.max(end);
                }
                self.homRefBlockBuffer.push(builder);
            }
            Incoming::Variant(vc) => {
                if beforeNextBlock || self.bufferEnd >= end || self.isBufferEmpty() {
                    Self::submitBase(&mut self.base, self.options, vc)?;
                    self.vcfOutputEnd = self.vcfOutputEnd.max(end);
                }
            }
        }
        if beforeNextBlock {
            self.removeCompleted(&completed);
        }
        self.homRefBlockBuffer.extend(tails);
        self.homRefBlockBuffer.sort_by_key(Builder::getStart);
        Ok(())
    }

    fn removeCompleted(&mut self, completed: &[usize]) {
        if completed.is_empty() {
            return;
        }
        let mut removed = completed.iter().copied().peekable();
        let mut index = 0;
        self.homRefBlockBuffer.retain(|_| {
            let keep = removed.next_if_eq(&index).is_none();
            index += 1;
            keep
        });
    }

    fn trimBlockToVariant(
        builder: &mut Builder,
        start: i32,
        end: i32,
        tails: &mut Vec<Builder>,
        reference: &mut ReferenceContext,
    ) -> HtsResult<(i32, bool)> {
        let blockStart = builder.getStart() as i32;
        let mut blockEnd = builder.getStop() as i32;
        let mut remove = false;
        if blockStart < start {
            let leftEnd = start.wrapping_sub(1);
            if blockEnd > end {
                let mut tail = Builder::fromBuilder(builder);
                Self::moveBuilderStart(&mut tail, end.wrapping_add(1), reference)?;
                tails.push(tail);
                // The Java local blockEnd changes only for a split. For
                // a simple right trim it still returns the original stop.
                blockEnd = leftEnd;
            }
            builder.attribute("END", leftEnd).stop(i64::from(leftEnd));
        } else {
            SimpleInterval::new(builder.getContig(), blockStart, blockEnd).map_err(internal)?;
            if blockEnd <= end {
                remove = true;
            } else {
                let next = end.wrapping_add(1);
                if blockEnd < next {
                    return Err(exception(UNREACHABLE, format!(
                        "ref block end overlaps variant end; current builder: {blockStart} to {blockEnd}"
                    )));
                }
                Self::moveBuilderStart(builder, next, reference)?;
            }
        }
        if builder.getStart() > builder.getStop() {
            return Err(exception(UNREACHABLE, format!(
                "builder start follows stop; current builder: {} to {}",
                builder.getStart(), builder.getStop()
            )));
        }
        Ok((blockEnd, remove))
    }

    fn flushRefBlockBuffer(&mut self) -> HtsResult<()> {
        for builder in &mut self.homRefBlockBuffer {
            builder.make().map_err(internal)
                .and_then(|vc| Self::submitBase(&mut self.base, self.options, vc))
                .map_err(|cause| {
                    let contig = builder.getContig().unwrap_or("null");
                    exception(GATK_EXCEPTION, format!(
                        "builder threw an exception at {contig}:{}\nCaused by: {}",
                        builder.getStart(), cause.1
                    ))
                })?;
            self.vcfOutputEnd = builder.getStop() as i32;
        }
        self.homRefBlockBuffer.clear();
        self.bufferEnd = 0;
        Ok(())
    }

    pub(crate) fn getVcfOutputEnd(&self) -> i32 {
        self.vcfOutputEnd
    }

    pub(crate) fn getCurrentContig(&self) -> Option<&str> {
        self.currentContig.as_deref()
    }

    pub(crate) fn getBufferEnd(&self) -> i32 {
        self.bufferEnd
    }

    pub(crate) fn isBufferEmpty(&self) -> bool {
        self.homRefBlockBuffer.is_empty()
    }

    pub(crate) fn getBufferStart(&self) -> i32 {
        self.homRefBlockBuffer.first().map_or(0, |b| b.getStart() as i32)
    }

    pub(crate) fn signalEndOfInput(&mut self) -> HtsResult<()> {
        self.flushRefBlockBuffer()?;
        self.base.signalEndOfInput()
    }
}
