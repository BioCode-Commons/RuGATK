//! VCF INFO fields derived from the supporting alignment pairs.
#![allow(non_snake_case)]
use crate::{
    gatksv_vcf_constants as C,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute as Value;
use std::collections::BTreeMap;

struct ChimericContigAlignmentEvidenceAnnotations<'a> {
    minMQ: i32,
    minAL: i32,
    sourceContigName: &'a str,
    insSeqMappings: &'a [String],
    goodNonCanonicalMappingSATag: &'a str,
}

impl<'a> ChimericContigAlignmentEvidenceAnnotations<'a> {
    fn new(simpleChimera: &'a SimpleChimera) -> Self {
        let a = &simpleChimera.regionWithLowerCoordOnContig;
        let b = &simpleChimera.regionWithHigherCoordOnContig;
        Self {
            minMQ: a.mapQual.min(b.mapQual),
            minAL: a.referenceSpan.size().min(b.referenceSpan.size())
                .wrapping_sub(AlignmentInterval::overlapOnContig(a, b)),
            sourceContigName: &simpleChimera.sourceContigName,
            insSeqMappings: &simpleChimera.insertionMappings,
            goodNonCanonicalMappingSATag: &simpleChimera.goodNonCanonicalMappingSATag,
        }
    }
}

pub fn getAssemblyEvidenceRelatedAnnotations(
    splitAlignmentEvidence: &[SimpleChimera],
) -> BTreeMap<&'static str, Value> {
    let mut annotations = splitAlignmentEvidence.iter()
        .map(ChimericContigAlignmentEvidenceAnnotations::new).collect::<Vec<_>>();
    annotations.sort_by(|a, b| a.sourceContigName.encode_utf16().cmp(b.sourceContigName.encode_utf16()));
    let mut attrs = BTreeMap::new();
    attrs.insert(C::TOTAL_MAPPINGS, Value::Integer(annotations.len() as i32));
    attrs.insert(C::HQ_MAPPINGS, Value::Long(annotations.iter()
        .filter(|item| item.minMQ == Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD).count() as i64));
    attrs.insert(C::MAPPING_QUALITIES, Value::String(annotations.iter()
        .map(|item| item.minMQ.to_string()).collect::<Vec<_>>().join(",")));
    attrs.insert(C::ALIGN_LENGTHS, Value::String(annotations.iter()
        .map(|item| item.minAL.to_string()).collect::<Vec<_>>().join(",")));
    attrs.insert(C::MAX_ALIGN_LENGTH, Value::Integer(annotations.iter()
        .map(|item| item.minAL).max().unwrap_or(0)));
    attrs.insert(C::CONTIG_NAMES, Value::String(annotations.iter()
        .map(|item| item.sourceContigName).collect::<Vec<_>>().join(",")));
    let mut mappings = annotations.iter().flat_map(|item| item.insSeqMappings).map(String::as_str)
        .collect::<Vec<_>>();
    if !mappings.is_empty() {
        mappings.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        attrs.insert(C::INSERTED_SEQUENCE_MAPPINGS, Value::String(mappings.join(",")));
    }
    let tags = annotations.iter().map(|item| item.goodNonCanonicalMappingSATag)
        .filter(|&tag| tag != NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME).collect::<Vec<_>>();
    if !tags.is_empty() {
        attrs.insert(C::CTG_GOOD_NONCANONICAL_MAPPING, Value::String(tags.join(",")));
    }
    attrs
}

#[cfg(feature = "gkl-bgzf")]
pub use calls::{EvidenceGroups, SimpleNovelAdjacencyAndChimericAlignmentEvidence};

#[cfg(feature = "gkl-bgzf")]
mod calls {
    use super::{getAssemblyEvidenceRelatedAnnotations, SimpleChimera, C};
    use crate::{
        failure::{Failure, HtsResult},
        sv_interval::SVInterval,
        sv_novel_adjacency::{InferredSvType, NovelAdjacencyAndAltHaplotype as Adjacency},
        sv_type::SvType,
        sv_vcf_reader::LabeledSVIntervalTree,
    };
    use ruhtsjdk::htsjdk::{
        samtools::SAMSequenceDictionary as Dict,
        variant::variantcontext::{VariantContext as Record, VariantContextBuilder as Builder},
    };
    use std::collections::HashMap;

    type Cnv = LabeledSVIntervalTree<Record>;

    #[derive(Debug, Eq, PartialEq)]
    pub struct SimpleNovelAdjacencyAndChimericAlignmentEvidence {
        adjacency: Adjacency,
        evidence: Vec<SimpleChimera>,
    }

    /// Keep the representative and the evidence in encounter order. A Java
    /// hash collision never merges two different adjacencies.
    #[derive(Default)]
    pub struct EvidenceGroups {
        buckets: HashMap<i32, Vec<usize>>,
        groups: Vec<SimpleNovelAdjacencyAndChimericAlignmentEvidence>,
    }

    impl EvidenceGroups {
        pub fn add(&mut self, key: Adjacency, evidence: SimpleChimera) -> HtsResult<()> {
            let bucket = self.buckets.entry(key.hashCode()?).or_default();
            for &index in bucket.iter() {
                if self.groups[index].adjacency == key {
                    self.groups[index].evidence.push(evidence);
                    return Ok(());
                }
            }
            bucket.push(self.groups.len());
            self.groups.push(SimpleNovelAdjacencyAndChimericAlignmentEvidence::new(key, vec![evidence]));
            Ok(())
        }

        pub fn intoGroups(self) -> Vec<SimpleNovelAdjacencyAndChimericAlignmentEvidence> {
            self.groups
        }
    }

    fn failure(error: impl std::fmt::Display) -> Failure {
        Failure(3, error.to_string())
    }

    fn formatExternalCNVCallAnnotation(record: &Record, sample: Option<&str>) -> HtsResult<String> {
        let genotype = record.getGenotype(sample).map_err(failure)?
            .ok_or_else(|| failure("java.lang.NullPointerException: CNV genotype is null"))?;
        let field = |key: &str| genotype.getExtendedAttribute(key)
            .map_or_else(|| "null".to_owned(), |value| value.to_string());
        Ok(format!("{}:{}:{}", record.getID(), field(C::COPY_NUMBER_FORMAT),
                   field(C::COPY_NUMBER_QUALITY_FORMAT)))
    }

    fn annotateWithExternalCNVCalls(
        ty: &SvType,
        builder: &mut Builder,
        dictionary: &Dict,
        calls: Option<&Cnv>,
        sample: Option<&str>,
    ) -> HtsResult<()> {
        let Some(calls) = calls else { return Ok(()) };
        let interval = SVInterval::new(
            dictionary.getSequenceIndex(ty.getVariantChromosome()),
            ty.getVariantStart(),
            ty.getVariantStop(),
        )?;
        let labels = calls.overlappers(interval)
            .map(|(_, call)| formatExternalCNVCallAnnotation(call, sample))
            .collect::<HtsResult<Vec<_>>>()?.join(",");
        if !labels.is_empty() {
            builder.attribute(C::EXTERNAL_CNV_CALLS, labels);
        }
        Ok(())
    }

    impl SimpleNovelAdjacencyAndChimericAlignmentEvidence {
        pub fn new(adjacency: Adjacency, evidence: Vec<SimpleChimera>) -> Self {
            Self { adjacency, evidence }
        }

        pub fn getNovelAdjacencyReferenceLocations(&self) -> &Adjacency {
            &self.adjacency
        }

        pub fn getAltHaplotypeSequence(&self) -> Option<&[u8]> {
            self.adjacency.getAltHaplotypeSequence()
        }

        pub fn getAlignmentEvidence(&self) -> &[SimpleChimera] {
            &self.evidence
        }

        pub fn equals(&self, other: Option<&Self>) -> bool {
            other == Some(self)
        }

        pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> HtsResult<i32> {
            let list = self.evidence.iter().fold(1i32, |h, item| {
                h.wrapping_mul(31).wrapping_add(item.hashCodeWithOperatorHashes(hashes))
            });
            Ok(self.adjacency.hashCode()?.wrapping_mul(31).wrapping_add(list))
        }

        pub fn hashCode(&self) -> HtsResult<i32> {
            self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
        }

        pub fn produceAnnotatedVcFromAssemblyEvidence(
            &self, ty: &SvType, dictionary: &Dict, calls: Option<&Cnv>, sample: Option<&str>,
        ) -> HtsResult<Builder> {
            let mut builder = ty.getBasicInformation();
            for (key, value) in self.adjacency.getComplication().toVariantAttributes() {
                builder.attribute(key, value);
            }
            for (key, value) in getAssemblyEvidenceRelatedAnnotations(&self.evidence) {
                builder.attribute(key, value);
            }
            if ty.typeName != C::BREAKEND_STR {
                if let Some(sequence) = self.getAltHaplotypeSequence().filter(|s| !s.is_empty()) {
                    let bases: String = sequence.iter().copied().map(char::from).collect();
                    builder.attribute(C::SEQ_ALT_HAPLOTYPE, bases);
                }
            }
            annotateWithExternalCNVCalls(ty, &mut builder, dictionary, calls, sample)?;
            Ok(builder)
        }

        pub fn produceLinkedAssemblyBasedVariants(
            &self, a: &InferredSvType, b: &InferredSvType, dictionary: &Dict,
            calls: Option<&Cnv>, sample: Option<&str>, link: &str,
        ) -> HtsResult<Vec<Record>> {
            let make = |ty: &SvType| self.produceAnnotatedVcFromAssemblyEvidence(ty, dictionary, calls, sample)?
                .makeOwned().map_err(failure);
            let first = make(&**a)?;
            let second = make(&**b)?;
            let mut x = Builder::fromOwnedVariant(first);
            let mut y = Builder::fromOwnedVariant(second);
            x.attribute(link, b.getInternalVariantId());
            y.attribute(link, a.getInternalVariantId());
            let unlink = |builder: &mut Builder| {
                builder.rmAttribute(C::INSERTED_SEQUENCE)
                    .rmAttribute(C::INSERTED_SEQUENCE_LENGTH)
                    .rmAttribute(C::SEQ_ALT_HAPLOTYPE);
            };
            if matches!(a, InferredSvType::Deletion(_)) {
                unlink(&mut x);
            } else if matches!(b, InferredSvType::Deletion(_)) {
                unlink(&mut y);
            }
            Ok(vec![x.makeOwned().map_err(failure)?, y.makeOwned().map_err(failure)?])
        }

        pub fn toVariantContexts(
            &self, types: &[InferredSvType], sample: Option<&str>, dictionary: &Dict, calls: Option<&Cnv>,
        ) -> HtsResult<Vec<Record>> {
            match types {
                [one] => Ok(vec![self.produceAnnotatedVcFromAssemblyEvidence(
                    one, dictionary, calls, sample,
                )?.makeOwned().map_err(failure)?]),
                [a, b] => {
                    let key = if matches!(a, InferredSvType::Breakend(_)) { C::BND_MATEID_STR } else { C::LINK };
                    self.produceLinkedAssemblyBasedVariants(a, b, dictionary, calls, sample, key)
                }
                _ => {
                    let names = types.iter().map(|t| (**t).to_string()).collect::<Vec<_>>().join(", ");
                    Err(failure(format!("org.broadinstitute.hellbender.exceptions.GATKException: Wrong number of variants sent for analysis: [{names}]\nWe currently only support 1 (symbolic simple or CPX) or 2 (BND mate pairs) variants for producing annotated variants.")))
                }
            }
        }
    }
}

/// Standalone, unregistered class-and-object encoding with default reference
/// tracking. This entry point starts a new object graph on each call.
#[cfg(feature = "gkl-bgzf")]
mod standalone {
    use super::{AlignmentInterval, SimpleChimera, SimpleNovelAdjacencyAndChimericAlignmentEvidence as Evidence};
    use crate::{
        failure::{Failure, HtsResult},
        sv_aligned_assembly::{fixed, javaLength, readCount, readInt, requiredString},
        sv_novel_adjacency::{KryoContext, NovelAdjacencyAndAltHaplotype as Adjacency, readVarInt},
        sv_read_metadata::KryoOutput,
        sv_strand_switch::StrandSwitch,
    };
    use std::io::{self, Read, Write};

    const CLASS: &str = "org.broadinstitute.hellbender.tools.spark.sv.discovery.inference.SimpleNovelAdjacencyAndChimericAlignmentEvidence";
    fn ioError(e: io::Error) -> Failure {
        Failure(3, e.to_string())
    }
    fn invalid(message: &str) -> Failure {
        Failure(3, format!("com.esotericsoftware.kryo.KryoException: {message}"))
    }

    fn writeChimera<W: Write>(output: &mut KryoOutput<W>, item: &SimpleChimera) -> io::Result<()> {
        output.writeString(Some(&item.sourceContigName))?;
        for arm in [&item.regionWithLowerCoordOnContig, &item.regionWithHigherCoordOnContig] {
            // The native chimera owns distinct interval values.
            output.writeBytes(&[1])?;
            arm.serialize(output)?;
        }
        output.writeInt(item.strandSwitch as i32)?;
        output.writeBytes(&[u8::from(item.isForwardStrandRepresentation)])?;
        output.writeInt(javaLength(item.insertionMappings.len())?)?;
        for name in &item.insertionMappings {
            output.writeString(Some(name))?;
        }
        output.writeString(Some(&item.goodNonCanonicalMappingSATag))
    }

    fn readArm(input: &mut impl Read, arms: &mut Vec<AlignmentInterval>) -> HtsResult<AlignmentInterval> {
        match readVarInt(input)? {
            1 => {
                let interval = AlignmentInterval::deserialize(input)?;
                arms.push(interval.clone());
                Ok(interval)
            }
            // References are encoded as id + 2. The enclosing evidence and
            // the nested complication occupy object IDs zero and one.
            reference if reference >= 4 => arms.get((reference - 4) as usize).cloned()
                .ok_or_else(|| invalid("Unknown alignment reference")),
            _ => Err(invalid("Invalid alignment reference")),
        }
    }

    fn readChimera(input: &mut impl Read, arms: &mut Vec<AlignmentInterval>) -> HtsResult<SimpleChimera> {
        let sourceContigName = requiredString(input)?;
        let regionWithLowerCoordOnContig = readArm(input, arms)?;
        let regionWithHigherCoordOnContig = readArm(input, arms)?;
        let strandSwitch = match readInt(input)? {
            0 => StrandSwitch::NO_SWITCH,
            1 => StrandSwitch::FORWARD_TO_REVERSE,
            2 => StrandSwitch::REVERSE_TO_FORWARD,
            i => return Err(Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length 3"))),
        };
        let isForwardStrandRepresentation = fixed::<1>(input)?[0] == 1;
        let count = readCount(input)?;
        let mut insertionMappings = Vec::with_capacity(count.min(128));
        for _ in 0..count {
            insertionMappings.push(requiredString(input)?);
        }
        Ok(SimpleChimera {
            sourceContigName, regionWithLowerCoordOnContig, regionWithHigherCoordOnContig,
            strandSwitch, isForwardStrandRepresentation, insertionMappings,
            goodNonCanonicalMappingSATag: requiredString(input)?,
        })
    }

    impl Evidence {
        pub fn writeClassAndObject(&self, writer: &mut impl Write) -> HtsResult<()> {
            let mut context = KryoContext::new(true, false);
            {
                let mut out = KryoOutput::new(&mut *writer);
                out.writeBytes(&[1, 0]).map_err(ioError)?;
                out.writeString(Some(CLASS)).map_err(ioError)?;
                out.writeBytes(&[1]).map_err(ioError)?;
                out.flush().map_err(ioError)?;
            }
            context.reserveWriteClassName();
            context.reserveWriteReference();
            self.getNovelAdjacencyReferenceLocations().serialize(&mut context, writer)?;
            let mut out = KryoOutput::new(writer);
            out.writeInt(javaLength(self.getAlignmentEvidence().len()).map_err(ioError)?).map_err(ioError)?;
            for item in self.getAlignmentEvidence() {
                writeChimera(&mut out, item).map_err(ioError)?;
            }
            out.flush().map_err(ioError)
        }

        pub fn readClassAndObject(input: &mut impl Read) -> HtsResult<Self> {
            if fixed::<2>(input)? != [1, 0] || requiredString(input)? != CLASS || fixed::<1>(input)? != [1] {
                return Err(invalid("Expected a new standalone chimeric evidence object"));
            }
            let mut context = KryoContext::new(true, false);
            context.reserveReadClassName();
            context.reserveReadReference();
            let key = Adjacency::deserialize(&mut context, input)?;
            let count = readCount(input)?;
            let mut evidence = Vec::with_capacity(count.min(128));
            let mut arms = Vec::new();
            for _ in 0..count {
                evidence.push(readChimera(input, &mut arms)?);
            }
            Ok(Self::new(key, evidence))
        }
    }
}
