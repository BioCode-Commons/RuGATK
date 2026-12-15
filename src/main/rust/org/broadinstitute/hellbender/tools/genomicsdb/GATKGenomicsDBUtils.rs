//! GenomicsDB import and export using the original protobuf and native bindings.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};

const CONFIG: &str = "org/genomicsdb/model/GenomicsDBExportConfiguration$ExportConfiguration";

const VID: &str = "org/genomicsdb/model/GenomicsDBVidMapProto$VidMappingPB";

const FIELD: &str = "org/genomicsdb/model/GenomicsDBVidMapProto$GenomicsDBFieldInfo";
const LENGTH: &str = "org/genomicsdb/model/GenomicsDBVidMapProto$FieldLengthDescriptorComponentPB";
const SUM: &str = "sum";
const ELEMENT_WISE_SUM: &str = "element_wise_sum";
const ELEMENT_WISE_FLOAT_SUM: &str = "element_wise_float_sum";
const ELEMENT_WISE_INT_SUM: &str = "element_wise_int_sum";
const HISTOGRAM_SUM: &str = "histogram_sum";
const GDB_TYPE_FLOAT: &str = "float";
const GDB_TYPE_INT: &str = "int";

type FieldIndex = std::collections::HashMap<String, i32>;

/// Called after constructing the original GenomicsDBImporter and before executeImport.
pub fn updateImportProtobufVidMapping(env: &mut JNIEnv, importer: &JObject) -> HtsResult<()> {
    env.with_local_frame(32, |env| {
        let mut vid = env
            .call_method(importer, "getProtobufVidMapping", format!("()L{VID};"), &[])?
            .l()?;
        if vid.is_null() {
            let location = crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.tools.genomicsdb.GATKGenomicsDBUtils",
                "updateImportProtobufVidMapping",
                "GATKGenomicsDBUtils.java",
                58,
            );
            return Err(crate::reference_types::Failure(
                2,
                "Could not get protobuf vid mappping object from GenomicsDBImporter".into(),
            )
            .with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException",
                &[location],
            ));
        }
        let index = getFieldNameToListIndexInProtobufVidMappingObject(env, &vid)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "RAW_MQandDP", ELEMENT_WISE_SUM)?;
        vid = updateAlleleSpecificINFOFieldCombineOperation(
            env,
            vid,
            &index,
            "AS_RAW_MQ",
            ELEMENT_WISE_FLOAT_SUM,
        )?;
        // MQ_DP is still used by early ReblockGVCF output.
        vid = updateINFOFieldCombineOperation(env, vid, &index, "MQ_DP", SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "QUALapprox", SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "VarDP", SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "RAW_GT_COUNT", ELEMENT_WISE_SUM)?;
        vid = updateAlleleSpecificINFOFieldCombineOperation(
            env,
            vid,
            &index,
            "AS_QUALapprox",
            ELEMENT_WISE_INT_SUM,
        )?;
        vid = updateFieldSetDisableRemapMissingAlleleToNonRef(env, vid, &index, "AS_RAW_MQ", true)?;
        vid =
            updateFieldSetDisableRemapMissingAlleleToNonRef(env, vid, &index, "AS_SB_TABLE", true)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "TREE_SCORE", SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "HAPCOMP", ELEMENT_WISE_SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "HAPDOM", ELEMENT_WISE_SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "ASSEMBLED_HAPS", SUM)?;
        vid = updateINFOFieldCombineOperation(env, vid, &index, "FILTERED_HAPS", SUM)?;
        env.call_method(
            importer,
            "updateProtobufVidMapping",
            format!("(L{VID};)V"),
            &[(&vid).into()],
        )?;
        Ok(())
    })
}

pub fn getFieldNameToListIndexInProtobufVidMappingObject(
    env: &mut JNIEnv,
    vid: &JObject,
) -> HtsResult<FieldIndex> {
    let count = env.call_method(vid, "getFieldsCount", "()I", &[])?.i()?;
    let mut index = FieldIndex::with_capacity(count as usize);
    let get = format!("(I)L{FIELD};");
    for i in 0..count {
        let name = env.with_local_frame(4, |env| {
            let field = env.call_method(vid, "getFields", &get, &[i.into()])?.l()?;
            crate::reference_types::text(env, &field, "getName")
        })?;
        index.insert(name, i);
    }
    Ok(index)
}

/// All three updates preserve the original message for an absent field.
/// For a present field the original protobuf builder preserves unknown fields.
fn updateField<'j>(
    env: &mut JNIEnv<'j>,
    vid: JObject<'j>,
    index: &FieldIndex,
    name: &str,
    update: impl FnOnce(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<JObject<'j>> {
    let Some(&i) = index.get(name).filter(|&&i| i >= 0) else {
        return Ok(vid);
    };
    env.with_local_frame_returning_local(36, |env| {
        let builder = env
            .call_method(&vid, "toBuilder", format!("()L{VID}$Builder;"), &[])?
            .l()?;
        let info = env
            .call_method(
                &builder,
                "getFieldsBuilder",
                format!("(I)L{FIELD}$Builder;"),
                &[i.into()],
            )?
            .l()?;
        update(env, &info)?;
        Ok(env
            .call_method(builder, "build", format!("()L{VID};"), &[])?
            .l()?)
    })
}

fn setString(env: &mut JNIEnv, info: &JObject, method: &str, value: &str) -> HtsResult<()> {
    let arg = env.new_string(value)?;
    env.call_method(
        info,
        method,
        format!("(Ljava/lang/String;)L{FIELD}$Builder;"),
        &[(&arg).into()],
    )?;
    Ok(())
}

pub fn updateINFOFieldCombineOperation<'j>(
    env: &mut JNIEnv<'j>,
    vid: JObject<'j>,
    index: &FieldIndex,
    fieldName: &str,
    newCombineOperation: &str,
) -> HtsResult<JObject<'j>> {
    updateField(env, vid, index, fieldName, |env, info| {
        setString(
            env,
            info,
            "setVCFFieldCombineOperation",
            newCombineOperation,
        )
    })
}

pub fn updateAlleleSpecificINFOFieldCombineOperation<'j>(
    env: &mut JNIEnv<'j>,
    vid: JObject<'j>,
    index: &FieldIndex,
    fieldName: &str,
    newCombineOperation: &str,
) -> HtsResult<JObject<'j>> {
    updateField(env, vid, index, fieldName, |env, info| {
        let length = env
            .call_static_method(LENGTH, "newBuilder", format!("()L{LENGTH}$Builder;"), &[])?
            .l()?;
        for method in ["clearLength", "clearVcfDelimiter", "clearType"] {
            env.call_method(info, method, format!("()L{FIELD}$Builder;"), &[])?;
        }
        for descriptor in ["R", "var"] {
            let value = env.new_string(descriptor)?;
            env.call_method(
                &length,
                "setVariableLengthDescriptor",
                format!("(Ljava/lang/String;)L{LENGTH}$Builder;"),
                &[(&value).into()],
            )?;
            let component = env
                .call_method(&length, "build", format!("()L{LENGTH};"), &[])?
                .l()?;
            env.call_method(
                info,
                "addLength",
                format!("(L{LENGTH};)L{FIELD}$Builder;"),
                &[(&component).into()],
            )?;
        }
        setString(env, info, "addVcfDelimiter", "|")?;
        setString(env, info, "addVcfDelimiter", ",")?;
        if newCombineOperation == HISTOGRAM_SUM {
            setString(env, info, "addType", GDB_TYPE_FLOAT)?;
            setString(env, info, "addType", GDB_TYPE_INT)?;
            setString(env, info, "setVCFFieldCombineOperation", HISTOGRAM_SUM)
        } else {
            setString(env, info, "setVCFFieldCombineOperation", ELEMENT_WISE_SUM)?;
            let element = if newCombineOperation == ELEMENT_WISE_FLOAT_SUM {
                GDB_TYPE_FLOAT
            } else {
                GDB_TYPE_INT
            };
            setString(env, info, "addType", element)
        }
    })
}

pub fn updateFieldSetDisableRemapMissingAlleleToNonRef<'j>(
    env: &mut JNIEnv<'j>,
    vid: JObject<'j>,
    index: &FieldIndex,
    fieldName: &str,
    value: bool,
) -> HtsResult<JObject<'j>> {
    updateField(env, vid, index, fieldName, |env, info| {
        env.call_method(
            info,
            "setDisableRemapMissingWithNonRef",
            format!("(Z)L{FIELD}$Builder;"),
            &[value.into()],
        )?;
        Ok(())
    })
}

/// Read the same JSON dialect as the importer's Java protobuf implementation.
pub fn getProtobufVidMappingFromJsonFile<'j>(
    env: &mut JNIEnv<'j>,
    vidmapJson: &str,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(12, |env| {
        let builder = env
            .call_static_method(VID, "newBuilder", format!("()L{VID}$Builder;"), &[])?
            .l()?;
        let parser = env
            .call_static_method(
                "com/google/protobuf/util/JsonFormat",
                "parser",
                "()Lcom/google/protobuf/util/JsonFormat$Parser;",
                &[],
            )?
            .l()?;
        let path = env.new_string(vidmapJson)?;
        let json = env
            .call_static_method(
                "org/genomicsdb/GenomicsDBUtils",
                "readEntireFile",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&path).into()],
            )?
            .l()?;
        env.call_method(
            parser,
            "merge",
            "(Ljava/lang/String;Lcom/google/protobuf/Message$Builder;)V",
            &[(&json).into(), (&builder).into()],
        )?;
        Ok(env
            .call_method(builder, "build", format!("()L{VID};"), &[])?
            .l()?)
    })
}

pub(crate) fn createExportConfiguration<'j>(
    env: &mut JNIEnv<'j>,
    workspace: &str,
    reference: &str,
    callset: &str,
    vidmap: &str,
    header: &str,
    options: crate::genomicsdb_options::GenomicsDBOptions,
) -> HtsResult<JObject<'j>> {
    let args = options.args;
    if args.useGcsHdfsConnector {
        env.call_static_method(
            "org/genomicsdb/GenomicsDBUtils",
            "useGcsHdfsConnector",
            "(Z)V",
            &[true.into()],
        )?;
    }
    let builder_class = format!("L{CONFIG}$Builder;");
    let builder = env
        .call_static_method(CONFIG, "newBuilder", format!("(){builder_class}"), &[])?
        .l()?;
    let ws = env.new_string(workspace)?;
    for (method, value) in [
        ("setWorkspace", workspace),
        ("setReferenceGenome", reference),
        ("setVidMappingFile", vidmap),
        ("setCallsetMappingFile", callset),
        ("setVcfHeaderFilename", header),
    ] {
        let value = env.new_string(value)?;
        env.call_method(
            &builder,
            method,
            format!("(Ljava/lang/String;){builder_class}"),
            &[(&value).into()],
        )?;
    }
    for (method, value) in [
        ("setProduceGTField", args.callGenotypes),
        ("setProduceGTWithMinPLValueForSpanningDeletions", false),
        ("setSitesOnlyQuery", false),
        (
            "setEnableSharedPosixfsOptimizations",
            args.sharedPosixFSOptimizations,
        ),
    ] {
        env.call_method(
            &builder,
            method,
            format!("(Z){builder_class}"),
            &[value.into()],
        )?;
    }
    for (method, value) in [
        (
            "setMaxDiploidAltAllelesThatCanBeGenotyped",
            args.maxDiploidAltAllelesThatCanBeGenotyped,
        ),
        ("setMaxGenotypeCount", options.maxGenotypeCount),
    ] {
        env.call_method(
            &builder,
            method,
            format!("(I){builder_class}"),
            &[value.into()],
        )?;
    }
    let default = env.new_string(crate::genomicsdb_constants::DEFAULT_ARRAY_NAME)?;
    if env
        .call_static_method(
            "org/genomicsdb/GenomicsDBUtils",
            "isGenomicsDBArray",
            "(Ljava/lang/String;Ljava/lang/String;)Z",
            &[(&ws).into(), (&default).into()],
        )?
        .z()?
    {
        env.call_method(
            &builder,
            "setArrayName",
            format!("(Ljava/lang/String;){builder_class}"),
            &[(&default).into()],
        )?;
    } else {
        env.call_method(
            &builder,
            "setGenerateArrayNameFromPartitionBounds",
            format!("(Z){builder_class}"),
            &[true.into()],
        )?;
    }
    Ok(env
        .call_method(&builder, "build", format!("()L{CONFIG};"), &[])?
        .l()?)
}

/// The two-Path overload. Pass a null optional index to resolve the .tbi sibling.
pub(crate) fn assertVariantFileIsCompressedAndIndexed(
    env: &mut JNIEnv,
    vcf: &JObject,
    index: &JObject,
) -> HtsResult<()> {
    use crate::java_stack_trace::{CallerScope, Site};
    use crate::reference_types::{text, Failure};
    let site = |line| {
        Site::new(
            "org.broadinstitute.hellbender.tools.genomicsdb.GATKGenomicsDBUtils",
            "assertVariantFileIsCompressedAndIndexed",
            "GATKGenomicsDBUtils.java",
            line,
        )
    };
    let raw = env
        .call_method(vcf, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    let lower = text(env, &raw, "toLowerCase")?;
    let extension = |env: &mut JNIEnv, field: &str| -> HtsResult<String> {
        let value = env
            .get_static_field(
                "htsjdk/samtools/util/FileExtensions",
                field,
                "Ljava/lang/String;",
            )?
            .l()?;
        text(env, &value, "toString")
    };
    let suffix = extension(env, "COMPRESSED_VCF")?;
    if !lower.ends_with(&suffix) {
        let path = text(env, vcf, "toString")?;
        let mut frames = vec![site(350)];
        frames.extend(CallerScope::frames());
        return Err(Failure(2,format!("Input variant files must be block compressed vcfs when using bypass-feature-reader, but {path} does not end with the standard file extension {suffix}"))
            .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException", &frames));
    }
    let sibling;
    let path = if index.is_null() {
        let file = env
            .call_method(vcf, "getFileName", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let name = text(env, &file, "toString")?;
        let suffix = extension(env, "COMPRESSED_VCF_INDEX")?;
        let name = env.new_string(format!("{name}{suffix}"))?;
        sibling = env
            .call_method(
                vcf,
                "resolveSibling",
                "(Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&name).into()],
            )?
            .l()?;
        &sibling
    } else {
        index
    };
    let _scope = CallerScope::enter(&[site(357)]);
    crate::io_utils::assertFileIsReadable(env, path)
}

pub fn genomicsDBGetAbsolutePath(env: &mut JNIEnv, path: &str) -> HtsResult<String> {
    // In addition to every URI containing ://, BucketUtils leaves file: paths alone.
    if path.contains("://") || path.starts_with("file:") {
        return Ok(path.to_owned());
    }
    let path = env.new_string(path)?;
    let file = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
    crate::reference_types::text(env, &file, "getAbsolutePath")
}

pub fn genomicsDBApppendPaths(env: &mut JNIEnv, parent: &str, path: &str) -> HtsResult<String> {
    if parent.contains("://") {
        let separator = if parent.ends_with('/') { "" } else { "/" };
        Ok(format!("{parent}{separator}{path}"))
    } else {
        crate::io_utils::appendPathToDir(env, parent, path)
    }
}
