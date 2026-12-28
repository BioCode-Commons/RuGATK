//! Classified assembly contigs, discarded mappings and SV signature checks.
#![allow(non_snake_case)]
use crate::sv_alignment_interval::AlignmentInterval;

pub const NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME: &str = "NONE";

pub fn hasIncompletePictureFromTwoAlignments(
    headAlignment: &AlignmentInterval,
    tailAlignment: &AlignmentInterval,
) -> bool {
    let one = &headAlignment.referenceSpan;
    let two = &tailAlignment.referenceSpan;
    if one.getContig() != two.getContig() {
        return false;
    }
    if one.contains(Some(two)) || two.contains(Some(one)) {
        return true;
    }
    if headAlignment.forwardStrand != tailAlignment.forwardStrand {
        one.overlaps(Some(two))
    } else if headAlignment.forwardStrand {
        one.getStart() > two.getStart() && one.getStart() <= two.getEnd()
    } else {
        two.getStart() > one.getStart() && two.getStart() <= one.getEnd()
    }
}
use crate::{
    failure::{Failure,HtsResult},
    sv_aligned_contig::AlignedContig,
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

#[allow(non_camel_case_types)]
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum AlignmentSignatureBasicType {NORMAL,UNKNOWN,SIMPLE_CHIMERA,COMPLEX}

#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum ReasonForAlignmentClassificationFailure {INCOMPLETE,AMBIGUOUS,UNINFORMATIVE}

#[derive(Debug,PartialEq,Eq)]
pub struct AssemblyContigWithFineTunedAlignments {
    sourceTig:AlignedContig,
    insertionMappings:Vec<String>,
    hasEquallyGoodAlnConfigurations:bool,
    saTAGForGoodMappingToNonCanonicalChromosome:String,
}

impl AssemblyContigWithFineTunedAlignments {
    pub fn new(contig:AlignedContig) -> Self {
        Self::withMappings(contig,Vec::new(),false,None)
    }

    pub fn withMappings(
        contig:AlignedContig, insertionMappings:Vec<String>,
        hasEquallyGoodAlnConfigurations:bool, goodMappingToNonCanonicalChromosome:Option<&AlignmentInterval>,
    ) -> Self {
        let tag=goodMappingToNonCanonicalChromosome.map(AlignmentInterval::toSATagString)
            .unwrap_or_else(||NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME.to_owned());
        Self::withSATag(contig,insertionMappings,hasEquallyGoodAlnConfigurations,tag)
    }

    pub fn withSATag(
        sourceTig:AlignedContig,insertionMappings:Vec<String>,
        hasEquallyGoodAlnConfigurations:bool,saTAGForGoodMappingToNonCanonicalChromosome:String,
    )->Self {
        Self{sourceTig,insertionMappings,hasEquallyGoodAlnConfigurations,saTAGForGoodMappingToNonCanonicalChromosome}
    }

    pub fn getSourceContig(&self)->&AlignedContig{&self.sourceTig}
    pub fn getAlignments(&self)->&[AlignmentInterval]{self.sourceTig.getAlignments()}
    pub fn getHeadAlignment(&self)->HtsResult<&AlignmentInterval>{self.sourceTig.getHeadAlignment()}
    pub fn getTailAlignment(&self)->HtsResult<&AlignmentInterval>{self.sourceTig.getTailAlignment()}
    pub fn getContigName(&self)->&str{self.sourceTig.getContigName()}
    pub fn getContigSequence(&self)->&[u8]{self.sourceTig.getContigSequence()}
    pub fn getInsertionMappings(&self)->&[String]{&self.insertionMappings}
    pub fn hasChimericAlignments(&self)->bool{self.getAlignments().len()>1}
    pub fn hasEquallyGoodAlnConfigurations(&self)->bool{self.hasEquallyGoodAlnConfigurations}
    pub fn getSAtagForGoodMappingToNonCanonicalChromosome(&self)->&str{
        &self.saTAGForGoodMappingToNonCanonicalChromosome
    }

    pub fn extractSimpleChimera(&self,dict:&SAMSequenceDictionary)->HtsResult<SimpleChimera>{
        let [first,second]=self.getAlignments() else {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: assembly contig sent to the wrong path: assumption that contig has only 2 good alignments is violated for\n{}",self.toString())));
        };
        SimpleChimera::new(first.clone(),second.clone(),self.insertionMappings.clone(),
            self.getContigName().to_owned(),self.saTAGForGoodMappingToNonCanonicalChromosome.clone(),dict)
    }

    pub fn getAlignmentSignatureBasicType(&self)->AlignmentSignatureBasicType{
        use AlignmentSignatureBasicType::*;
        if self.hasEquallyGoodAlnConfigurations || self.hasIncompletePicture(){return UNKNOWN;}
        match self.getAlignments().len(){
            1 if self.insertionMappings.is_empty()=>NORMAL,
            0|1=>UNKNOWN,
            2=>SIMPLE_CHIMERA,
            _=>COMPLEX,
        }
    }

    pub fn getReasonForAlignmentClassificationFailure(&self)->HtsResult<ReasonForAlignmentClassificationFailure>{
        use ReasonForAlignmentClassificationFailure::*;
        if self.hasEquallyGoodAlnConfigurations {Ok(AMBIGUOUS)}
        else if self.hasIncompletePicture(){Ok(INCOMPLETE)}
        else if !self.insertionMappings.is_empty() && !self.hasChimericAlignments(){Ok(UNINFORMATIVE)}
        else {Err(Failure(3,format!("java.lang.UnsupportedOperationException: operating on contig without a suspicious alignment signature, contig: {}",self.toString())))}
    }

    fn hasIncompletePicture(&self)->bool{
        match self.getAlignments(){
            []|[_]=>false,
            [one,two]=>hasIncompletePictureFromTwoAlignments(one,two),
            [head,middle @ ..,tail]=>Self::hasIncompletePictureFromMultipleAlignments(head,middle,tail),
        }
    }
    fn hasIncompletePictureFromMultipleAlignments(
        head:&AlignmentInterval,middle:&[AlignmentInterval],tail:&AlignmentInterval,
    )->bool{
        let a=&head.referenceSpan;
        let b=&tail.referenceSpan;
        if a.getContig()!=b.getContig() || head.forwardStrand!=tail.forwardStrand
           || a.contains(Some(b)) || b.contains(Some(a)){return true;}
        let start=a.getStart().min(b.getStart());
        let end=a.getEnd().max(b.getEnd());
        if middle.iter().any(|hit|{
            let m=&hit.referenceSpan;
            m.getContig()==a.getContig() && m.getStart()<=end && start<=m.getEnd()
                && (m.getStart()<start||m.getEnd()>end)
        }) {return true;}
        if head.forwardStrand {a.getStart()>=b.getStart()} else {a.getEnd()<=b.getEnd()}
    }

    pub fn toString(&self)->String{
        format!("AssemblyContigWithFineTunedAlignments{{sourceTig={}, insertionMappings=[{}], hasEquallyGoodAlnConfigurations={}, saTAGForGoodMappingToNonCanonicalChromosome='{}'}}",
            self.sourceTig.toString(),self.insertionMappings.join(", "),self.hasEquallyGoodAlnConfigurations,self.saTAGForGoodMappingToNonCanonicalChromosome)
    }
    pub fn equals(&self,other:Option<&Self>)->bool{other==Some(self)}
    pub fn hashCode(&self)->i32{self.hashCodeWithOperatorHashes(&crate::sv_aligned_contig::DEFAULT_OPERATOR_HASHES)}
    pub fn hashCodeWithOperatorHashes(&self,hashes:&[i32;9])->i32{
        use rupicard_jdk::java::lang::object::JavaHash;
        let insertions=self.insertionMappings.iter().fold(1i32,|h,s|h.wrapping_mul(31).wrapping_add(s.java_hash()));
        self.sourceTig.hashCodeWithOperatorHashes(hashes).wrapping_mul(31).wrapping_add(insertions)
            .wrapping_mul(31).wrapping_add(i32::from(self.hasEquallyGoodAlnConfigurations))
            .wrapping_mul(31).wrapping_add(self.saTAGForGoodMappingToNonCanonicalChromosome.java_hash())
    }
}

impl AssemblyContigWithFineTunedAlignments {
    pub(crate) fn serialize<W: std::io::Write>(
        &self, output: &mut crate::sv_read_metadata::KryoOutput<W>,
    ) -> std::io::Result<()> {
        self.sourceTig.serialize(output)?;
        output.writeInt(crate::sv_aligned_assembly::javaLength(self.insertionMappings.len())?)?;
        for mapping in &self.insertionMappings {
            output.writeString(Some(mapping))?;
        }
        output.writeBytes(&[u8::from(self.hasEquallyGoodAlnConfigurations)])?;
        output.writeString(Some(&self.saTAGForGoodMappingToNonCanonicalChromosome))
    }

    pub(crate) fn deserialize(input: &mut impl std::io::Read) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{fixed,readCount,requiredString};
        let source=AlignedContig::deserialize(input)?;
        let size=readCount(input)?;
        let mut mappings=Vec::with_capacity(size.min(128));
        for _ in 0..size {
            mappings.push(requiredString(input)?);
        }
        let equivalent=fixed::<1>(input)?[0]==1;
        Ok(Self::withSATag(source,mappings,equivalent,requiredString(input)?))
    }
}
