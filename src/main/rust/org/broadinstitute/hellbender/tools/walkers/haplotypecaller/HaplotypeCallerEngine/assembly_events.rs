//! HaplotypeCallerEngine's optional pre-filter VCF. GATK 4.7 iterates the
//! priority queue in heap order, including repeated events across regions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    haplotype_event_native::Event,
    variant_walker_base_native::{internal, writerError},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::RuntimeIOException, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext, VariantContextComparator,
        },
        vcf::VCFHeader,
    },
};

pub(super) struct AssemblyEventWriter {
    writer: Box<dyn VariantContextWriter>,
    comparator: VariantContextComparator,
    queue: Vec<VariantContext>,
}

fn outputError(err: std::io::Error) -> Failure {
    if let Some(cause) = err
        .get_ref()
        .and_then(|e| e.downcast_ref::<RuntimeIOException>())
    {
        return crate::queryname_sam::exception("htsjdk.samtools.util.RuntimeIOException", cause);
    }
    if err.kind() == std::io::ErrorKind::InvalidInput
        && err.to_string().starts_with("Features added out of order:")
    {
        return crate::queryname_sam::exception("java.lang.IllegalArgumentException", err);
    }
    writerError(err)
}

impl AssemblyEventWriter {
    pub(super) fn open(
        path: &str,
        dictionary: &SAMSequenceDictionary,
        mut header: VCFHeader,
    ) -> HtsResult<Self> {
        let file = HtsPath::new(path).map_err(internal)?;
        let path = file.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder.clearOptions();
        builder.setOutputPath(path).map_err(writerError)?;
        if VariantContextWriterBuilder::determineOutputTypeFromFile(path).map_err(writerError)?
            == OutputType::UNSPECIFIED
        {
            builder
                .setOutputFileType(OutputType::VCF)
                .map_err(writerError)?;
        }
        builder.setReferenceDictionary(Some(dictionary.clone()));
        builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
        builder.setOption(Options::INDEX_ON_THE_FLY);
        let comparator = VariantContextComparator::fromDictionary(dictionary).map_err(internal)?;
        let mut writer = builder.build().map_err(outputError)?;
        writer.writeHeader(&mut header).map_err(outputError)?;
        Ok(Self {
            writer,
            comparator,
            queue: Vec::with_capacity(200),
        })
    }

    pub(super) fn addAssembledVariantsToEventMapOutput(
        &mut self,
        events: &[Event],
    ) -> HtsResult<()> {
        for event in events {
            // Upstream streams the first 200 entries without removing them.
            if self.queue.len() >= 300 {
                for vc in self.queue.iter().take(200) {
                    self.writer.add(vc.clone()).map_err(outputError)?;
                }
            }
            let mut i = self.queue.len();
            self.queue.push(event.convertToVariantContext("assembly")?);
            while i > 0 {
                let parent = (i - 1) / 2;
                if self
                    .comparator
                    .compare(&self.queue[i], &self.queue[parent])
                    .map_err(internal)?
                    >= 0
                {
                    break;
                }
                self.queue.swap(i, parent);
                i = parent;
            }
        }
        Ok(())
    }

    pub(super) fn close(mut self) -> HtsResult<()> {
        for event in self.queue {
            self.writer.add(event).map_err(outputError)?;
        }
        self.writer.close().map_err(outputError)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::{samtools::SAMSequenceRecord, variant::variantcontext::Allele};
    use std::{
        fs,
        time::{SystemTime, UNIX_EPOCH},
    };

    fn fixture(suffix: &str) -> (std::path::PathBuf, AssemblyEventWriter) {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("rugatk-events-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let dict =
            SAMSequenceDictionary::fromSequences([SAMSequenceRecord::new("20", 1000).unwrap()])
                .unwrap();
        let mut header = VCFHeader::new();
        header.setSequenceDictionary(&dict).unwrap();
        let out =
            AssemblyEventWriter::open(dir.join(suffix).to_str().unwrap(), &dict, header).unwrap();
        (dir, out)
    }

    fn event(pos: i32) -> Event {
        Event::new(
            "20",
            pos,
            &Allele::create(b"C", true).unwrap(),
            &Allele::create(b"T", false).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn event_queue_streams_without_removing_the_first_two_hundred() {
        let (dir, mut out) = fixture("events.vcf");
        let input = (1..=301).map(event).collect::<Vec<_>>();
        out.addAssembledVariantsToEventMapOutput(&input).unwrap();
        out.close().unwrap();
        let text = fs::read_to_string(dir.join("events.vcf")).unwrap();
        let positions = text
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                assert_eq!(line.split('\t').count(), 8);
                line.split('\t').nth(1).unwrap().parse::<i32>().unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(positions, (1..=200).chain(1..=301).collect::<Vec<_>>());
        assert!(dir.join("events.vcf.idx").metadata().unwrap().len() > 0);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn tabix_reports_when_queue_iteration_is_out_of_order() {
        let (dir, mut out) = fixture("events.vcf.gz");
        out.addAssembledVariantsToEventMapOutput(&[event(1), event(3), event(2)])
            .unwrap();
        let failure = out.close().unwrap_err();
        assert_eq!(failure.0, 3);
        assert!(
            failure
                .1
                .starts_with("java.lang.IllegalArgumentException: Features added out of order:"),
            "{}",
            failure.1
        );
        assert!(!dir.join("events.vcf.gz.tbi").exists());
        fs::remove_dir_all(dir).unwrap();
    }
}
