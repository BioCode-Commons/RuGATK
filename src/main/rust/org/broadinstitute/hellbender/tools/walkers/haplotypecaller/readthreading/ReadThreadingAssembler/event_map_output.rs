//! Optional site-only output from the untrimmed local assembly.
#![allow(non_snake_case)]
use super::{LocalAssembly, ReadThreadingAssembler};
use crate::{
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::createVCFWriterWithClosePolicy,
    haplotype_caller_engine_native::{writeHeader, HaplotypeCallerWriter, HeaderArguments},
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{writer::Options, VariantContext, VariantContextComparator},
        vcf::VCFMetadataLine,
    },
};

pub(crate) struct AssembledEventMapVariants {
    writer: HaplotypeCallerWriter,
    comparator: VariantContextComparator,
    queue: Vec<VariantContext>,
}

impl AssembledEventMapVariants {
    pub(crate) fn open(
        raw: &str,
        dictionary: &SAMSequenceDictionary,
        samples: &[&str],
        header: impl FnOnce() -> HtsResult<(HeaderArguments, Vec<VCFMetadataLine>)>,
        warn: impl FnOnce(&str),
    ) -> HtsResult<Self> {
        let path = HtsPath::new(raw).map_err(|e| exception(e.className(), e.getMessage()))?;
        if !path.getScheme().eq_ignore_ascii_case("file") {
            return Err(Failure(69, format!(
                "HaplotypeCaller does not yet write assembly variants with scheme {}",
                path.getScheme(),
            )));
        }
        let output = path.toPath().map_err(|e| exception(e.className(), e.getMessage()))?;
        // HaplotypeCallerEngine creates this writer directly, even in GVCF mode.
        // If the rest of the engine constructor fails (e.g. opening the
        // PairHMM stream), shutdown never closes this writer. Do not flush
        // the pending header on drop in that case.
        let mut writer = HaplotypeCallerWriter::Direct(createVCFWriterWithClosePolicy(
            output,
            Some(dictionary.clone()),
            false,
            [Options::DO_NOT_WRITE_GENOTYPES, Options::INDEX_ON_THE_FLY],
            warn,
            true,
        )?);
        let comparator = VariantContextComparator::fromDictionary(dictionary)
            .map_err(|e| exception(e.className(), e))?;
        let (args, descriptions) = header()?;
        writeHeader(&mut writer, dictionary, samples, Vec::new(), descriptions, &args)?;
        Ok(Self { writer, comparator, queue: Vec::with_capacity(200) })
    }

    // PriorityQueue.siftUpUsingComparator keeps the parent on ties. Its
    // array layout is observable during both prefix writes and shutdown.
    fn add(&mut self, vc: VariantContext) -> HtsResult<()> {
        let mut child = self.queue.len();
        let mut slot = child;
        while slot > 0 {
            let parent = (slot - 1) / 2;
            if self.comparator.compare(&vc, &self.queue[parent])
                .map_err(|e| exception(e.className(), e))? >= 0
            {
                break;
            }
            slot = parent;
        }
        self.queue.push(vc);
        while child != slot {
            let parent = (child - 1) / 2;
            self.queue.swap(child, parent);
            child = parent;
        }
        Ok(())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        for event in self.queue {
            self.writer.add(event)?;
        }
        self.writer.close()
    }
}

impl ReadThreadingAssembler {
    pub(crate) fn addAssembledVariantsToEventMapOutput(
        untrimmedAssemblyResult: &mut LocalAssembly<'_, '_>,
        output: &mut AssembledEventMapVariants,
        maxMnpDistance: i32,
    ) -> HtsResult<()> {
        for event in untrimmedAssemblyResult.getVariationEvents(maxMnpDistance)? {
            // GATK 4.7 streams the first 200 entries before each subsequent
            // insertion. It never removes them from the queue.
            if output.queue.len() >= 300 {
                for vc in output.queue.iter().take(200) {
                    output.writer.add(vc.clone())?;
                }
            }
            output.add(event.convertToVariantContext("assembly")?)?;
        }
        Ok(())
    }
}
