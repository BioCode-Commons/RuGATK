//! Registration order for Spark Kryo and the independent FuncotationMap copy.
//! Only the two GATK read serializers are instantiated here. The registry
//! supplies the generic Spark and collection codecs and owns numeric IDs.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    sam_record_serializer::SAMRecordSerializer,
    sam_record_to_gatk_read_adapter_serializer::SAMRecordToGATKReadAdapterSerializer,
};
use ruhtsjdk::htsjdk::{
    samtools::{BAMRecord, SAMRecord},
    variant::{
        variantcontext::Allele,
        vcf::{VCFHeaderLineType, VCFInfoHeaderLine},
    },
};
use std::io::{Read, Write};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Serializer {
    Default,
    Field,
    UnmodifiableCollections,
    ImmutableMap,
    ReadAdapter,
    SamRecord,
    Pair,
}

pub enum ReadSerializer {
    Adapter(SAMRecordToGATKReadAdapterSerializer),
    Record(SAMRecordSerializer),
}

impl Serializer {
    pub fn newReadSerializer(self) -> Option<ReadSerializer> {
        match self {
            Self::ReadAdapter => Some(ReadSerializer::Adapter(SAMRecordToGATKReadAdapterSerializer::new())),
            Self::SamRecord => Some(ReadSerializer::Record(SAMRecordSerializer::new())),
            _ => None,
        }
    }
}

impl ReadSerializer {
    pub fn write(&mut self, out: &mut impl Write, record: &mut SAMRecord) -> HtsResult<()> {
        match self {
            Self::Adapter(codec) => codec.write(out, record),
            Self::Record(codec) => codec.write(out, record),
        }
    }

    pub fn read(&self, input: &mut impl Read) -> HtsResult<BAMRecord> {
        match self {
            Self::Adapter(codec) => codec.read(input),
            Self::Record(codec) => codec.read(input),
        }
    }
}

/// Initial values supplied to the copy engine before field deserialization.
pub enum InitialValue {
    TableFuncotation {
        fields: Vec<(String, String)>,
        allele: Allele,
        name: &'static str,
    },
    VcfFuncotationMetadata(Vec<VCFInfoHeaderLine>),
    Info(VCFInfoHeaderLine),
    SimpleAllele(Allele),
}

pub type Instantiator = fn() -> HtsResult<InitialValue>;

pub trait Registry {
    type Error;
    fn register(
        &mut self, class: &'static str, serializer: Serializer, instantiate: Option<Instantiator>,
    ) -> Result<(), Self::Error>;
}

#[derive(Default)]
pub struct GATKRegistrator;

impl GATKRegistrator {
    pub const CLASS_NAME: &'static str = "org.broadinstitute.hellbender.engine.spark.GATKRegistrator";

    pub fn new() -> Self {
        Self
    }

    pub fn registerFuncotationMapDependencies<R: Registry>(kryo: &mut R) -> Result<(), R::Error> {
        const TABLE: &str = "org.broadinstitute.hellbender.tools.funcotator.dataSources.TableFuncotation";
        const META: &str = "org.broadinstitute.hellbender.tools.funcotator.metadata.VcfFuncotationMetadata";
        kryo.register(TABLE, Serializer::Default, Some(|| Ok(InitialValue::TableFuncotation {
            fields: Vec::new(), allele: Allele::UNSPECIFIED_ALTERNATE_ALLELE, name: "TEMP",
        })))?;
        kryo.register(META, Serializer::Default, Some(||
            Ok(InitialValue::VcfFuncotationMetadata(Vec::new()))))?;
        kryo.register("htsjdk.variant.vcf.VCFInfoHeaderLine", Serializer::Default, Some(||
            VCFInfoHeaderLine::new("TMP", 2, VCFHeaderLineType::String, "")
                .map(InitialValue::Info).map_err(|e| Failure(3, e.to_string()))))?;
        kryo.register("htsjdk.variant.variantcontext.SimpleAllele", Serializer::Default, Some(||
            Allele::createAlternate(b"TCGA").map(InitialValue::SimpleAllele)
                .map_err(|e| Failure(3, e.to_string()))))
    }

    pub fn registerClasses<R: Registry>(&self, kryo: &mut R) -> Result<(), R::Error> {
        self.registerGATKClasses(kryo)
    }

    fn registerGATKClasses<R: Registry>(&self, kryo: &mut R) -> Result<(), R::Error> {
        use Serializer::*;
        // Guava 32.1.3 returns RegularImmutableMap for both zero and two
        // entries. Keep both calls, leaving replacement and ID reuse to Kryo.
        const CLASSES: &[(&str, Serializer)] = &[
            ("java.util.Collections$CopiesList", Field),
            ("java.util.Collections$UnmodifiableMap", UnmodifiableCollections),
            ("java.util.Collections$UnmodifiableRandomAccessList", UnmodifiableCollections),
            ("com.google.common.collect.RegularImmutableMap", ImmutableMap),
            ("com.google.common.collect.SingletonImmutableBiMap", ImmutableMap),
            ("com.google.common.collect.RegularImmutableMap", ImmutableMap),
            ("org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter", ReadAdapter),
            ("htsjdk.samtools.SAMRecord", SamRecord),
            ("htsjdk.samtools.BAMRecord", SamRecord),
            ("htsjdk.samtools.SAMFileHeader", Default),
            ("htsjdk.samtools.SAMFileHeader$GroupOrder", Default),
            ("htsjdk.samtools.SAMFileHeader$SortOrder", Default),
            ("htsjdk.samtools.SAMProgramRecord", Default),
            ("htsjdk.samtools.SAMReadGroupRecord", Default),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.sparkrecords.EmptyFragment", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.sparkrecords.Fragment", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.sparkrecords.FlowModeFragment", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.sparkrecords.Pair", Pair),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.sparkrecords.Passthrough", Field),
            ("org.broadinstitute.hellbender.tools.spark.transforms.markduplicates.MarkDuplicatesSparkUtils$IndexPair", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.ReadsKey", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.ReadsKey$KeyForFragment", Field),
            ("org.broadinstitute.hellbender.utils.read.markduplicates.ReadsKey$KeyForPair", Field),
        ];
        for &(name, serializer) in CLASSES {
            kryo.register(name, serializer, None)?;
        }
        Ok(())
    }
}
