//! Interpret fine-tuned two-alignment contigs. Type inference happens once
//! per distinct adjacency before truth evaluation, as in the cached RDD.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    sv_break_end_type::ReferenceReader,
    sv_chimeric_alignment_evidence::{
        EvidenceGroups, SimpleNovelAdjacencyAndChimericAlignmentEvidence as Evidence,
    },
    sv_discovery_input_metadata::SvDiscoveryInputMetaData,
    sv_discovery_utils::{evaluateIntervalsAndNarls, TruthEvaluation},
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments as Contig,
    sv_novel_adjacency::{InferredSvType, NovelAdjacencyAndAltHaplotype as Adjacency},
    sv_simple_chimera::SimpleChimera,
    reference_spark_source::ReferenceSparkSource,
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary as Dict, variant::variantcontext::VariantContext};

type TypedEvidence = (Evidence, Vec<InferredSvType>);

fn getNovelAdjacencyAndEvidence(
    contig: &Contig, dictionary: &Dict,
) -> HtsResult<(Adjacency, SimpleChimera)> {
    let chimera = contig.extractSimpleChimera(dictionary)?;
    let key = Adjacency::fromChimera(&chimera, contig.getContigSequence(), dictionary)?;
    Ok((key, chimera))
}

fn inferType(evidence: Evidence, reference: &mut ReferenceReader<'_>) -> HtsResult<TypedEvidence> {
    let types = evidence.getNovelAdjacencyReferenceLocations().toSimpleOrBNDTypes(reference)?;
    Ok((evidence, types))
}

pub fn inferTypeFromSingleContigSimpleChimera(
    contigs: &[Contig], dictionary: &Dict, reference: &mut ReferenceReader<'_>,
) -> HtsResult<Vec<TypedEvidence>> {
    let mut groups = EvidenceGroups::default();
    for contig in contigs {
        if SimpleChimera::splitPairStrongEnoughEvidenceForCA(
            contig.getHeadAlignment()?, contig.getTailAlignment()?,
        ) {
            let (key, chimera) = getNovelAdjacencyAndEvidence(contig, dictionary)?;
            groups.add(key, chimera)?;
        }
    }
    groups.intoGroups().into_iter().map(|group| inferType(group, reference)).collect()
}

fn evaluateNarls<F>(
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    typed: &[TypedEvidence],
    truth: Option<TruthEvaluation<'_>>,
) -> HtsResult<()> {
    evaluateIntervalsAndNarls(metadata, typed.iter().map(|(e, _)| e.getNovelAdjacencyReferenceLocations()), truth)
}

pub fn makeInterpretation<F>(
    contigs: &[Contig],
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    truth: Option<TruthEvaluation<'_>>,
) -> HtsResult<Vec<VariantContext>> {
    let data = metadata.getReferenceData();
    let dictionary = data.getReferenceSequenceDictionaryBroadcast();
    let source = data.getReferenceBroadcast();
    let typed = inferTypeFromSingleContigSimpleChimera(
        contigs, dictionary, &mut |window| Ok(source.getBases(window)?.as_ref().to_vec()),
    )?;
    evaluateNarls(metadata, &typed, truth)?;
    let sample = metadata.getSampleSpecificData();
    let mut records = Vec::new();
    for (evidence, types) in typed {
        records.extend(evidence.toVariantContexts(
            &types, sample.getSampleId(), dictionary, sample.getCnvCallsBroadcast(),
        )?);
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        gatksv_vcf_constants as V,
        simple_interval::SimpleInterval,
        sv_aligned_contig::AlignedContig,
        sv_alignment_interval::AlignmentInterval as Arm,
        sv_breakpoint_complications::{BreakpointComplications as Comp, ComplicationKind},
        sv_contig_chimeric_alignment_interpreter::{gatherEvidence, inferSimpleTypeFromNovelAdjacency},
        sv_discovery_utils::readBreakpointsFromNarls,
        sv_inferred_type::TypeInferredFromSimpleChimera as Kind,
        sv_novel_adjacency::KryoContext,
        sv_strand_switch::StrandSwitch,
    };
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;

    fn dictionary() -> Dict {
        Dict::fromSequences(vec![
            SAMSequenceRecord::new("20", 60_000_000).unwrap(),
            SAMSequenceRecord::new("21", 40_000_000).unwrap(),
        ]).unwrap()
    }

    fn bases(window: &SimpleInterval) -> HtsResult<Vec<u8>> {
        Ok(vec![b'A'; window.size() as usize])
    }

    fn point(name: &str, start: i32) -> SimpleInterval {
        SimpleInterval::new(Some(name), start, start).unwrap()
    }

    fn contig(name: &str, mq: i32, length: i32) -> Contig {
        let a = Arm::fromSATag(&format!("20,101,+,{length}M{length}S,{mq},0,100")).unwrap();
        let b = Arm::fromSATag(&format!("20,301,+,{length}S{length}M,{mq},0,100")).unwrap();
        Contig::new(AlignedContig::new(name.into(), vec![b'A'; length as usize * 2], Some(vec![b, a])).unwrap())
    }

    fn replacement(gap: i32, added: usize) -> Adjacency {
        Adjacency::new(
            point("20", 200), point("20", 200 + gap), StrandSwitch::NO_SWITCH,
            Comp::fromSequences(ComplicationKind::SimpleInsDelOrReplacement, String::new(), "T".repeat(added)),
            Kind::RPL, Some(vec![b'T'; added]),
        )
    }

    #[test]
    fn group_first_then_fetch_reference_and_sort_names_for_annotation() {
        let dict = dictionary();
        let tigs = [contig("z", 60, 50), contig("b", 19, 50), contig("a", 20, 50)];
        let mut count = 0;
        let calls = inferTypeFromSingleContigSimpleChimera(&tigs, &dict, &mut |window| {
            count += 1;
            bases(window)
        }).unwrap();
        assert_eq!(count, 1);
        assert_eq!(calls.len(), 1);
        let (group, types) = &calls[0];
        assert_eq!(group.getAlignmentEvidence().len(), 2);
        assert_eq!(group.getAlignmentEvidence()[0].sourceContigName, "z");
        let records = group.toVariantContexts(types, None, &dict, None).unwrap();
        assert_eq!(records.len(), 1);
        let rec = &records[0];
        assert_eq!(rec.getID(), "DEL_20_150_300");
        assert_eq!(rec.getAttributeAsString(V::CONTIG_NAMES, "").as_deref(), Some("a,z"));
        assert_eq!(rec.getAttributeAsString(V::MAPPING_QUALITIES, "").as_deref(), Some("20,60"));
        assert_eq!(rec.getAttributeAsInt(V::SVLEN, 0).unwrap(), -150);
        assert!(rec.getAttribute(V::SEQ_ALT_HAPLOTYPE).is_none());
        let iterative = gatherEvidence(tigs.iter().map(Contig::getSourceContig), &dict).unwrap();
        assert_eq!(iterative.len(), 1);
        assert_eq!(iterative[0].getAlignmentEvidence().len(), 1);
    }

    #[test]
    fn exact_thresholds_differ_for_the_two_interpreters() {
        for (mq, len, simple, iterative) in [
            (19, 50, 0, 0), (20, 29, 0, 0), (20, 30, 1, 0),
            (59, 50, 1, 0), (60, 49, 1, 0), (60, 50, 1, 1),
        ] {
            let tigs = [contig("tig", mq, len)];
            let dict = dictionary();
            assert_eq!(inferTypeFromSingleContigSimpleChimera(&tigs, &dict, &mut bases).unwrap().len(), simple);
            assert_eq!(gatherEvidence([tigs[0].getSourceContig()], &dict).unwrap().len(), iterative);
        }
    }

    #[test]
    fn overlap_fixture_keeps_the_inner_reverse_mapping() {
        // Geometry of ContigChimericAlignmentIterativeInterpreterUnitTest.
        // The inserted bases are synthetic. The reverse CIGAR is in reference order.
        let dict = dictionary();
        let arms = [
            "20,23102785,+,519M1006S,60,1,100",
            "20,23103196,-,968S42M515S,60,2,100",
            "20,23103633,+,555S970M,60,3,100",
        ].iter().map(|tag| Arm::fromSATag(tag).unwrap()).collect();
        let mut sequence = vec![b'A'; 1525];
        sequence[519..555].fill(b'G');
        let contig = AlignedContig::new("asm00001:tig0001".into(), sequence, Some(arms)).unwrap();
        let calls = gatherEvidence([&contig], &dict).unwrap();
        assert_eq!(calls.len(), 1);
        let group = &calls[0];
        assert_eq!(group.getAlignmentEvidence()[0].insertionMappings,
                   ["516_557_20:23103196-23103237_-_515S42M968S_60_2_100_O"]);
        assert_eq!(group.getAltHaplotypeSequence(), Some(&[b'G'; 36][..]));
        assert_eq!(group.getNovelAdjacencyReferenceLocations().getComplication()
            .getInsertedSequenceForwardStrandRep(), "G".repeat(36));
    }

    #[test]
    fn linked_replacement_cleans_only_the_deletion_and_honors_both_cutoffs() {
        let dict = dictionary();
        for (gap, added, kinds) in [(49, 50, vec!["INS"]), (50, 49, vec!["DEL"]), (50, 50, vec!["DEL", "INS"])] {
            let event = replacement(gap, added);
            let simple = event.toSimpleOrBNDTypes(&mut bases).unwrap();
            assert_eq!(inferSimpleTypeFromNovelAdjacency(&event, &mut bases).unwrap().to_string(), "DEL");
            let records = Evidence::new(event, vec![]).toVariantContexts(&simple, None, &dict, None).unwrap();
            assert_eq!(records.iter().map(|v| v.getAttributeAsString(V::SVTYPE, "").unwrap()).collect::<Vec<_>>(), kinds);
            if records.len() == 2 {
                for (index, record) in records.iter().enumerate() {
                    assert_eq!(record.getAttributeAsString(V::LINK, "").as_deref(), Some(records[1-index].getID()));
                    for key in [V::INSERTED_SEQUENCE, V::INSERTED_SEQUENCE_LENGTH, V::SEQ_ALT_HAPLOTYPE] {
                        assert_eq!(record.getAttribute(key).is_some(), index == 1);
                    }
                }
            }
        }
    }

    #[test]
    fn breakends_use_reciprocal_mate_ids_without_alt_haplotypes() {
        let event = Adjacency::new(
            point("20", 200), point("21", 300), StrandSwitch::NO_SWITCH,
            Comp::fromSequences(ComplicationKind::InterChromosome, String::new(), "TG".into()),
            Kind::INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER, Some(b"TG".to_vec()),
        );
        let types = event.toSimpleOrBNDTypes(&mut bases).unwrap();
        let records = Evidence::new(event, vec![]).toVariantContexts(&types, None, &dictionary(), None).unwrap();
        assert_eq!(records.len(), 2);
        for (i, record) in records.iter().enumerate() {
            assert_eq!(record.getAttributeAsString(V::BND_MATEID_STR, "").as_deref(), Some(records[1-i].getID()));
            assert!(record.getAttribute(V::SEQ_ALT_HAPLOTYPE).is_none());
            assert!(record.getAttribute(V::LINK).is_none());
        }
    }

    #[test]
    fn shared_context_read_and_write_ids_remain_independent() {
        let key = replacement(80, 65);
        let mut context = KryoContext::new(true, false);
        let mut bytes = Vec::new();
        key.serialize(&mut context, &mut bytes).unwrap();
        key.serialize(&mut context, &mut bytes).unwrap();
        let mut input = bytes.as_slice();
        let first = Adjacency::deserialize(&mut context, &mut input).unwrap();
        let second = Adjacency::deserialize(&mut context, &mut input).unwrap();
        assert_eq!(first, key);
        assert!(first.sharesComplicationWith(&second));
        assert!(input.is_empty());
        context.reset();
        let mut fresh = Vec::new();
        key.serialize(&mut context, &mut fresh).unwrap();
        assert!(bytes.starts_with(&fresh));
    }

    #[test]
    fn standalone_evidence_round_trip_consumes_exactly_one_graph() {
        let dict = dictionary();
        let tigs = [contig("a", 60, 50), contig("b", 60, 50)];
        let groups = gatherEvidence(tigs.iter().map(Contig::getSourceContig), &dict).unwrap();
        let evidence = &groups[0];
        let mut bytes = Vec::new();
        evidence.writeClassAndObject(&mut bytes).unwrap();
        let mut input = bytes.as_slice();
        let result = Evidence::readClassAndObject(&mut input).unwrap();
        assert!(input.is_empty());
        assert!(result.equals(Some(evidence)));
        assert_eq!(result.hashCode().unwrap(), evidence.hashCode().unwrap());
        for len in [0, 1, bytes.len() / 2, bytes.len() - 1] {
            assert!(Evidence::readClassAndObject(&mut &bytes[..len]).is_err());
        }
    }

    #[test]
    fn truth_intervals_use_both_endpoints_and_homology_once() {
        let event = Adjacency::new(
            point("20", 200), point("20", 300), StrandSwitch::NO_SWITCH,
            Comp::fromSequences(ComplicationKind::SimpleInsDelOrReplacement, "ATT".into(), String::new()),
            Kind::SIMPLE_DEL, Some(vec![]),
        );
        let tree = readBreakpointsFromNarls([&event, &event], &dictionary(), 20).unwrap();
        let ranges = tree.iter().map(|(i, _)| (i.getStart(), i.getEnd())).collect::<Vec<_>>();
        assert_eq!(ranges, [(177, 223), (277, 323)]);
    }

    #[test]
    fn absent_types_and_empty_insertions_cannot_create_calls() {
        let key = replacement(0, 0);
        assert!(inferSimpleTypeFromNovelAdjacency(&key, &mut |_| panic!("early error must not query bases")).is_err());
        assert!(Evidence::new(key, vec![]).toVariantContexts(&[], None, &dictionary(), None).is_err());
    }
}
