//! Traversal of a local VCF or BCF feature source with the release HTSJDK reader.
#![allow(non_snake_case)]
use crate::{
    feature_interval_iterator::{consume, queryNextInterval},
    index_utils::{createSequenceDictionaryFromFeatureIndex, isSequenceDictionaryFromIndex},
    interval_argument_collection::IntervalArgumentCollection,
    reference_types::{exists, hts_path, nio, pending, text, Failure, HtsResult},
    variant_walker::VariantWalker,
};
use jni::{objects::JObject, JNIEnv};

fn getSequenceDictionary<'a>(
    env: &mut JNIEnv<'a>,
    header: &JObject,
    path: &JObject,
    has_index: bool,
) -> HtsResult<JObject<'a>> {
    let dict = env
        .call_method(
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?;
    if !dict.is_null() && !env.call_method(&dict, "isEmpty", "()Z", &[])?.z()? {
        return Ok(dict);
    }
    if has_index {
        return createSequenceDictionaryFromFeatureIndex(env, path);
    }
    Ok(JObject::null())
}

pub(crate) fn iterator(
    env: &mut JNIEnv,
    input: &str,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
) -> HtsResult<()> {
    iterator_with_reference(env, input, args, walker, &JObject::null(), false)
}

pub(crate) fn iterator_with_reference(
    env: &mut JNIEnv,
    input: &str,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
    reference_dict: &JObject,
    disable_dictionary_validation: bool,
) -> HtsResult<()> {
    let hts = hts_path(env, input)?;
    let path = nio(env, &hts)?;
    let absolute = env
        .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let pathname = text(env, &absolute, "toString")?;
    if !exists(env, &path)? {
        let uri = env
            .call_method(&absolute, "toUri", "()Ljava/net/URI;", &[])?
            .l()?;
        let uri = text(env, &uri, "toString")?;
        return Err(Failure(
            2,
            format!("Couldn't read file {uri}. Error was: It doesn't exist."),
        ));
    }
    let reader = env.new_object(
        "htsjdk/variant/vcf/VCFFileReader",
        "(Ljava/nio/file/Path;Z)V",
        &[(&path).into(), false.into()],
    )?;
    let result = (|| {
        let has_index = env.call_method(&reader, "isQueryable", "()Z", &[])?.z()?;
        let compressed = env.call_static_method(
            "htsjdk/samtools/util/IOUtil", "hasBlockCompressedExtension", "(Ljava/nio/file/Path;)Z", &[(&path).into()]
        )?.z()?;
        if !has_index && compressed {
            return Err(Failure(2, format!("An index is required but was not found for file drivingVariantFile:{pathname}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
        }
        let header = env.call_method(&reader, "getFileHeader", "()Lhtsjdk/variant/vcf/VCFHeader;", &[])?.l()?;
        if args.intervalsSpecified() || (!reference_dict.is_null() && !disable_dictionary_validation) {
            let feature_dict = getSequenceDictionary(env, &header, &path, has_index)?;
            let dict = if !reference_dict.is_null() && (feature_dict.is_null() || isSequenceDictionaryFromIndex(env, &feature_dict)?) {
                reference_dict
            } else {
                &feature_dict
            };
            let intervals = if args.intervalsSpecified() {
              if dict.is_null() {
                return Err(Failure(2, concat!(
                    "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                    "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                    "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                    "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
                ).into()));
            }
            &args.getTraversalParameters(env, dict)?.0[..]
            } else {
                &[]
            };
            if !disable_dictionary_validation && !reference_dict.is_null() && !feature_dict.is_null() {
                let reference = crate::reference_types::get_sequences(env, reference_dict)?;
                let features = crate::reference_types::get_sequences(env, &feature_dict)?;
                crate::sequence_dictionary_utils::validateDictionaries("reference", &reference, "features", &features, false)?;
            }
            if !intervals.is_empty() {
                if !has_index {
                    return Err(Failure(2, format!("Input {pathname} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
                }
                walker.onTraversalStart(env, &header)?;
                let pipeline=crate::variant_walker_base::VariantWalkerBase::new(walker);
                return queryNextInterval(env, &reader, dict, intervals, walker,&pipeline);
            }
        }
        walker.onTraversalStart(env, &header)?;
        let it = env.call_method(&reader, "iterator", "()Lhtsjdk/samtools/util/CloseableIterator;", &[])?.l()?;
        let pipeline=crate::variant_walker_base::VariantWalkerBase::new(walker);
        consume(env, &it, None, walker,&pipeline)
    })().map_err(|e| pending(env, e));
    let closed = env
        .call_method(&reader, "close", "()V", &[])
        .map(|_| ())
        .map_err(|e| pending(env, e.into()));
    result.and(closed)
}
