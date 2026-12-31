//! Hidden ExampleReadWalkerWithVariants command and its ordered feature tracks.
use super::{
    open_output, write_error, write_read, GATKPath, HtsResult, Output, ParsedArguments,
    ReadTraversal, SAMRecord,
};
use crate::{
    auto_closeable_collection::AutoCloseableCollection,
    example_interval_walker::{variant_inputs, write_overlap},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::InputHeaders,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMSequenceDictionary},
    variant::vcf::VCFReader,
};
use std::{io::Write, path::Path};

pub(super) struct VariantSources {
    tracks: Vec<(String, FeatureDataSource)>,
    grouped: bool,
}

impl VariantSources {
    pub(super) fn open(
        a: &ParsedArguments<'_>,
        temp: Option<&Path>,
        header: &SAMFileHeader,
        cram: bool,
        reference: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        let inputs = variant_inputs(a, false)?;
        let mut tracks = Vec::with_capacity(inputs.len());
        let mut dictionaries = Vec::new();
        for (i, input) in inputs.iter().enumerate() {
            crate::example_variant_walker::check_variant(input.asHtsPath(), temp)?;
            let source = FeatureDataSource::new(input.getFeaturePath(), input.getTag())?;
            if !inputs[..i].contains(input) {
                dictionaries.extend(source.getSequenceDictionary()?);
            }
            tracks.push((
                input.getName()?.as_deref().unwrap_or("null").to_owned(),
                source,
            ));
        }
        if !dictionaries.is_empty()
            && a.get("disable-sequence-dictionary-validation") != Some("true")
        {
            InputHeaders::validate_feature_headers(
                None,
                reference,
                Some(header.getSequenceDictionary()),
                cram,
                &dictionaries.iter().collect::<Vec<_>>(),
            )?;
        }
        Ok(Self {
            tracks,
            grouped: a.get("groupVariantsBySource") == Some("true"),
        })
    }
    pub(super) fn write(&mut self, out: &mut impl Write, read: &SAMRecord) -> HtsResult<()> {
        let loc = crate::read_walker_spark::getReadInterval(read)?;
        let prefix = if self.grouped { "\t" } else { "" };
        for (name, source) in &mut self.tracks {
            if self.grouped {
                writeln!(out, "From source {name}").map_err(write_error)?;
            }
            if let Some(l) = &loc {
                for v in source.getValues(l.getContig(), l.getStart(), l.getEnd(), 1000)? {
                    write_overlap(out, v, prefix, ":")?;
                }
            }
        }
        writeln!(out).map_err(write_error)
    }
    pub(super) fn close(&mut self) -> HtsResult<()> {
        AutoCloseableCollection::new(std::mem::take(&mut self.tracks))
            .close(|(_, mut t)| t.reader.close().map_err(user))
    }
}

struct ExampleReadWalkerWithVariants {
    out: Output,
    sources: VariantSources,
}
impl ExampleReadWalkerWithVariants {
    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        write_read(&mut self.out, &read, format_args!("Read"))?;
        self.sources.write(&mut self.out, &read)
    }
    fn close(&mut self) -> HtsResult<()> {
        self.out
            .flush()
            .map_err(write_error)
            .and(self.sources.close())
    }
}

pub(super) fn traverse(
    reads: ReadTraversal<'_>,
    a: &ParsedArguments<'_>,
    temp: Option<&Path>,
) -> HtsResult<()> {
    let cram = reads.source.has_cram;
    let reference = GATKPath::fromArguments(a, "reference")?
        .map(|p| {
            crate::gatk_spark_tool::GATKSparkTool::initializeReference(p.asHtsPath())
                .map(|(_, d)| d)
        })
        .transpose()?;
    reads.traverse_partial(
        a,
        |header| {
            let sources = VariantSources::open(a, temp, header, cram, reference.as_ref())?;
            Ok(ExampleReadWalkerWithVariants {
                out: open_output(a)?,
                sources,
            })
        },
        |_| Ok(()),
        ExampleReadWalkerWithVariants::apply,
        ExampleReadWalkerWithVariants::close,
        |_, _| false,
    )
}
