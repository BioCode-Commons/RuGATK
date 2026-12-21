//! Write assembly haplotypes and realigned evidence to the HC BAM destination.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    assembly_based_caller_argument_collection::WriterType,
    assembly_based_caller_utils::CALLABLE_REGION_TAG,
    assembly_result::SharedHaplotype,
    cigar_utils::CigarElement,
    haplotype::Haplotype,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, CallerScope, Site},
    reference_confidence_model::{ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG},
    reference_types::{Failure, HtsResult},
    sam_file_destination::SAMFileDestination,
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject, JValue},
    JNIEnv,
};

pub const DEFAULT_HAPLOTYPE_READ_GROUP_ID: &str = "ArtificialHaplotypeRG";
pub const DEFAULT_GATK3_HAPLOTYPE_READ_GROUP_ID: &str = "ArtificialHaplotype";
const BEST_HAPLOTYPE_MQ: i32 = 60;
const OTHER_MQ: i32 = 0;
const EXT_COLLAPSED_TAG: &str = "XC";
const EXT_SPECIAL_TAG: &str = "XS";

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.haplotype.HaplotypeBAMWriter",
        method,
        "HaplotypeBAMWriter.java",
        line,
    )
}

pub struct HaplotypeBAMWriter {
    uniqueNameCounter: i64,
    addSpecialTag: bool,
    output: SAMFileDestination,
    writerType: WriterType,
}

impl HaplotypeBAMWriter {
    pub fn new(
        env: &mut JNIEnv,
        writerType: WriterType,
        path: &JObject,
        index: bool,
        md5: bool,
        header: &JObject,
    ) -> HtsResult<Self> {
        let group =
            (writerType != WriterType::NO_HAPLOTYPES).then_some(DEFAULT_HAPLOTYPE_READ_GROUP_ID);
        let caller = site("<init>", 85);
        let _scope = CallerScope::enter(&[caller]);
        let output = SAMFileDestination::new(env, path, index, md5, header, group)
            .at_pending(env, caller)?;
        Ok(Self::withDestination(writerType, output))
    }

    pub fn withDestination(writerType: WriterType, output: SAMFileDestination) -> Self {
        Self {
            uniqueNameCounter: 1,
            addSpecialTag: false,
            output,
            writerType,
        }
    }

    pub fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.output.close(env).at_pending(env, site("close", 113))
    }

    pub fn setAddSpecialTag(&mut self, addSpecialTag: bool) {
        self.addSpecialTag = addSpecialTag;
    }

    /// The caller supplies the iteration order of the final Java HashSet, including
    /// any reference added after its construction. Empty likelihoods omit evidence.
    #[allow(clippy::too_many_arguments)]
    pub fn writeReadsAlignedToHaplotypes(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        paddedReferenceLoc: &SimpleInterval,
        bestHaplotypes: &[SharedHaplotype],
        calledHaplotypes: &[SharedHaplotype],
        readLikelihoods: &[SampleEvidenceLikelihoods],
        reads: &[&[GlobalRef]],
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        match self.writerType {
            WriterType::CALLED_HAPLOTYPES | WriterType::CALLED_HAPLOTYPES_NO_READS => {
                if calledHaplotypes.is_empty() {
                    return Ok(());
                }
                self.writeHaplotypesAsReads(
                    env,
                    calledHaplotypes,
                    calledHaplotypes,
                    paddedReferenceLoc,
                    callableRegion,
                )
                .at_pending(env, site("writeReadsAlignedToHaplotypes", 145))?;
            }
            WriterType::ALL_POSSIBLE_HAPLOTYPES => {
                self.writeHaplotypesAsReads(
                    env,
                    haplotypes,
                    bestHaplotypes,
                    paddedReferenceLoc,
                    callableRegion,
                )
                .at_pending(env, site("writeReadsAlignedToHaplotypes", 148))?;
            }
            WriterType::NO_HAPLOTYPES => {}
        }
        if self.writerType == WriterType::CALLED_HAPLOTYPES_NO_READS || readLikelihoods.is_empty() {
            return Ok(());
        }
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let start = env.new_string(ORIGINAL_SOFTCLIP_START_TAG)?;
            let end = env.new_string(ORIGINAL_SOFTCLIP_END_TAG)?;
            for (sample, likelihoods) in readLikelihoods.iter().enumerate() {
                for &index in likelihoods.evidence() {
                    let read = reads
                        .get(sample)
                        .and_then(|pool| pool.get(index))
                        .ok_or_else(|| Failure(3, "Invalid BAM evidence index".into()))?
                        .as_obj();
                    env.with_local_frame(12, |env| -> HtsResult<()> {
                        if hasAttribute(env, read, &start)? || hasAttribute(env, read, &end)? {
                            // SAMRecordToGATKReadAdapter.copy uses ReadUtils.cloneSAMRecord.
                            let copy =
                                invoke!(env, read, "clone", "()Ljava/lang/Object;", &[])?.l()?;
                            setAttribute(env, &copy, &start, &JObject::null())?;
                            setAttribute(env, &copy, &end, &JObject::null())?;
                            self.writeReadAgainstHaplotype(env, &copy)
                                .at_pending(env, site("writeReadsAlignedToHaplotypes", 162))
                        } else {
                            self.writeReadAgainstHaplotype(env, read)
                                .at_pending(env, site("writeReadsAlignedToHaplotypes", 164))
                        }
                    })?;
                }
            }
            Ok(())
        })
    }

    fn writeReadAgainstHaplotype(&self, env: &mut JNIEnv, read: &JObject) -> HtsResult<()> {
        self.output
            .add(env, read)
            .at_pending(env, site("writeReadAgainstHaplotype", 186))
    }

    fn writeHaplotypesAsReads(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        bestHaplotypes: &[SharedHaplotype],
        paddedReferenceLoc: &SimpleInterval,
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        // The LinkedHashSet is only queried for membership. In both common HC
        // paths the two collections are identical, including iteration order.
        let same = std::ptr::eq(haplotypes, bestHaplotypes);
        for (index, haplotype) in haplotypes.iter().enumerate() {
            let hap = haplotype.borrow();
            let best = same || bestHaplotypes.iter().any(|h| hap.equals(&h.borrow()));
            env.with_local_frame(64, |env| {
                self.writeHaplotype(
                    env,
                    &hap,
                    paddedReferenceLoc,
                    best,
                    callableRegion,
                    index as i32,
                )
                .at_pending(env, site("writeHaplotypesAsReads", 207))
            })?;
        }
        Ok(())
    }

    fn writeHaplotype(
        &mut self,
        env: &mut JNIEnv,
        haplotype: &Haplotype,
        paddedRefLoc: &SimpleInterval,
        isAmongBestHaplotypes: bool,
        callableRegion: Option<&SimpleInterval>,
        haplotype_count: i32,
    ) -> HtsResult<()> {
        let header = self.output.getBAMOutputHeader();
        let record = env.new_object(
            "htsjdk/samtools/SAMRecord",
            "(Lhtsjdk/samtools/SAMFileHeader;)V",
            &[header.into()],
        )?;
        let bases = env.byte_array_from_slice(haplotype.getBases())?;
        invoke!(env, &record, "setReadBases", "([B)V", &[(&bases).into()])?;
        let offset = haplotype.getAlignmentStartHapwrtRef();
        let start = paddedRefLoc.getStart().wrapping_add(offset);
        invoke!(env, &record, "setAlignmentStart", "(I)V", &[start.into()])?;
        let qualities = env.byte_array_from_slice(&vec![b'!'; haplotype.getBases().len()])?;
        invoke!(
            env,
            &record,
            "setBaseQualities",
            "([B)V",
            &[(&qualities).into()]
        )?;
        let cigar = samCigar(env, haplotype.getCigar())?;
        invoke!(
            env,
            &record,
            "setCigar",
            "(Lhtsjdk/samtools/Cigar;)V",
            &[(&cigar).into()]
        )?;
        let mq = if isAmongBestHaplotypes {
            BEST_HAPLOTYPE_MQ
        } else {
            OTHER_MQ
        };
        invoke!(env, &record, "setMappingQuality", "(I)V", &[mq.into()])?;
        let tag = env.new_string(self.output.getHaplotypeSampleTag())?;
        let counter = self.uniqueNameCounter;
        self.uniqueNameCounter = counter.wrapping_add(1);
        let name = env.new_object(
            "java/lang/StringBuilder",
            "(Ljava/lang/String;)V",
            &[(&tag).into()],
        )?;
        appendChar(env, &name, b'_')?;
        invoke!(
            env,
            &name,
            "append",
            "(J)Ljava/lang/StringBuilder;",
            &[counter.into()]
        )?;
        appendChar(env, &name, b'_')?;
        appendInt(env, &name, haplotype_count)?;
        let name = invoke!(env, &name, "toString", "()Ljava/lang/String;", &[])?.l()?;
        invoke!(
            env,
            &record,
            "setReadName",
            "(Ljava/lang/String;)V",
            &[(&name).into()]
        )?;
        let hash = haplotype.hashCode(env)?;
        let value = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[hash.into()],
            )?
            .l()?;
        setAttribute(env, &record, &tag, &value)?;
        invoke!(
            env,
            &record,
            "setReadUnmappedFlag",
            "(Z)V",
            &[JValue::Bool(0)]
        )?;
        let contig = env.new_string(paddedRefLoc.getContig())?;
        let index = invoke!(
            env,
            header,
            "getSequenceIndex",
            "(Ljava/lang/String;)I",
            &[(&contig).into()]
        )?
        .i()?;
        invoke!(env, &record, "setReferenceIndex", "(I)V", &[index.into()])?;
        let group = self.output.getHaplotypeReadGroupID().ok_or_else(|| {
            Failure(
                3,
                "java.util.NoSuchElementException: No value present".into(),
            )
        })?;
        let key = env.new_string("RG")?;
        let group = env.new_string(group)?;
        setAttribute(env, &record, &key, &group)?;
        let reverse = env
            .get_static_field(
                "htsjdk/samtools/SAMFlag",
                "READ_REVERSE_STRAND",
                "Lhtsjdk/samtools/SAMFlag;",
            )?
            .l()?;
        let flags = invoke!(env, &reverse, "intValue", "()I", &[])?.i()?;
        invoke!(env, &record, "setFlags", "(I)V", &[flags.into()])?;
        let region = if let Some(region) = callableRegion {
            let key = env.new_string(CALLABLE_REGION_TAG)?;
            let text = env.new_string(region.toString())?;
            setAttribute(env, &record, &key, &text)?;
            Some(text)
        } else {
            None
        };
        if haplotype.isCollapsed() {
            let key = env.new_string(EXT_COLLAPSED_TAG)?;
            let one = env.new_string("1")?;
            setAttribute(env, &record, &key, &one)?;
        }
        if self.addSpecialTag {
            let key = env.new_string(EXT_SPECIAL_TAG)?;
            let builder = env.new_object("java/lang/StringBuilder", "()V", &[])?;
            appendInt(env, &builder, i32::from(haplotype.isReference()))?;
            appendChar(env, &builder, b',')?;
            invoke!(
                env,
                &builder,
                "append",
                "(D)Ljava/lang/StringBuilder;",
                &[haplotype.getScore().into()]
            )?;
            appendChar(env, &builder, b',')?;
            appendInt(env, &builder, offset)?;
            appendChar(env, &builder, b',')?;
            if let Some(text) = region {
                invoke!(
                    env,
                    &builder,
                    "append",
                    "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
                    &[(&text).into()]
                )?;
            }
            let value = invoke!(env, &builder, "toString", "()Ljava/lang/String;", &[])?.l()?;
            setAttribute(env, &record, &key, &value)?;
        }
        self.output
            .add(env, &record)
            .at_pending(env, site("writeHaplotype", 259))
    }
}

fn appendChar(env: &mut JNIEnv, builder: &JObject, c: u8) -> HtsResult<()> {
    invoke!(
        env,
        builder,
        "append",
        "(C)Ljava/lang/StringBuilder;",
        &[JValue::Char(c.into())]
    )?;
    Ok(())
}

fn appendInt(env: &mut JNIEnv, builder: &JObject, i: i32) -> HtsResult<()> {
    invoke!(
        env,
        builder,
        "append",
        "(I)Ljava/lang/StringBuilder;",
        &[i.into()]
    )?;
    Ok(())
}

fn hasAttribute(env: &mut JNIEnv, read: &JObject, key: &JObject) -> HtsResult<bool> {
    let value = invoke!(
        env,
        read,
        "getAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[key.into()]
    )?
    .l()?;
    Ok(!value.is_null())
}

fn setAttribute(env: &mut JNIEnv, read: &JObject, key: &JObject, value: &JObject) -> HtsResult<()> {
    invoke!(
        env,
        read,
        "setAttribute",
        "(Ljava/lang/String;Ljava/lang/Object;)V",
        &[key.into(), value.into()]
    )?;
    Ok(())
}

fn samCigar<'j>(env: &mut JNIEnv<'j>, elements: Option<&[CigarElement]>) -> HtsResult<JObject<'j>> {
    let Some(elements) = elements else {
        return Ok(JObject::null());
    };
    let cigar = env.new_object("htsjdk/samtools/Cigar", "()V", &[])?;
    for element in elements {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let operator = env
                .call_static_method(
                    "htsjdk/samtools/CigarOperator",
                    "characterToEnum",
                    "(I)Lhtsjdk/samtools/CigarOperator;",
                    &[i32::from(element.operator).into()],
                )?
                .l()?;
            let part = env.new_object(
                "htsjdk/samtools/CigarElement",
                "(ILhtsjdk/samtools/CigarOperator;)V",
                &[element.length.into(), (&operator).into()],
            )?;
            invoke!(
                env,
                &cigar,
                "add",
                "(Lhtsjdk/samtools/CigarElement;)V",
                &[(&part).into()]
            )?;
            Ok(())
        })?;
    }
    Ok(cigar)
}
