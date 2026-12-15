//! Driving variant sources for MultiVariantWalker. The feature manager owns
//! separate query readers. Only driving readers set the codec source name.
#![allow(non_snake_case)]
use crate::{
    feature_data_source::{getFeatureReader, getSequenceDictionary, ReaderOrigin},
    feature_input::FeatureInput,
    feature_manager::FeatureManager,
    genomicsdb_options::GenomicsDBOptions,
    reference_types::{dictionary, get_sequences, pending, Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::VariantWalker,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::{cell::OnceCell, collections::HashMap};

struct Source {
    name: String,
    reader: GlobalRef,
    supportsRandomAccess: bool,
}

pub(crate) struct MultiVariantDataSource<'j> {
    sources: Vec<Source>,
    pub(crate) header: JObject<'j>,
    pub(crate) dictionary: JObject<'j>,
    pub(crate) samples: JObject<'j>,
}

impl<'j> MultiVariantDataSource<'j> {
    pub(crate) fn new() -> Self {
        Self {
            sources: Vec::new(),
            header: JObject::null(),
            dictionary: JObject::null(),
            samples: JObject::null(),
        }
    }

    pub(crate) fn initializeDrivingVariants(
        &mut self,
        e: &mut JNIEnv<'j>,
        features: &mut FeatureManager,
        paths: &[String],
        options: GenomicsDBOptions,
        validate: bool,
    ) -> HtsResult<()> {
        let mut driving = Vec::new();
        for path in paths {
            let input = FeatureInput::from_argument(path, None);
            let name = input.getName(e)?;
            if paths[..driving.len()].contains(path) {
                return Err(Failure(
                    2,
                    format!(
                        "Bad input: Feature inputs must be unique: {}",
                        input.toString(e)?
                    ),
                )
                .with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    &crate::multi_variant_walker::drivingCallers(80),
                ));
            }
            let codec = OnceCell::new();
            features.addFrom(e, path, None, options, ReaderOrigin::MultiQuery(&codec))?;
            driving.push((input, name, codec));
        }
        let mut headers = Vec::new();
        for (input, name, codec) in driving {
            let data = getFeatureReader(
                e,
                input,
                ReaderOrigin::MultiDriving(codec.get(), &name),
                Some(options),
            )?;
            let reader = e.new_global_ref(&data.reader)?;
            self.sources.push(Source {
                name,
                reader,
                supportsRandomAccess: data.supportsRandomAccess,
            });
            let h = e
                .call_method(&data.reader, "getHeader", "()Ljava/lang/Object;", &[])?
                .l()?;
            let dict = getSequenceDictionary(e, &h, &data.path, data.hasIndex)?;
            headers.push((h, dict));
        }
        if validate {
            self.validateAllSequenceDictionaries(e, &headers)?;
        }
        let list = e.new_object("java/util/ArrayList", "()V", &[])?;
        for (header, dict) in &headers {
            if dictionary(e, header)?.is_null() && !dict.is_null() {
                e.call_method(
                    header,
                    "setSequenceDictionary",
                    "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                    &[dict.into()],
                )?;
            }
            e.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[header.into()])?;
        }
        self.header = if headers.len() > 1 {
            let lines = e
                .call_static_method(
                    "htsjdk/variant/vcf/VCFUtils",
                    "smartMergeHeaders",
                    "(Ljava/util/Collection;Z)Ljava/util/Set;",
                    &[(&list).into(), true.into()],
                )?
                .l()?;
            e.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;)V",
                &[(&lines).into()],
            )?
        } else {
            e.new_local_ref(
                &headers
                    .first()
                    .ok_or_else(|| {
                        Failure(
                            3,
                            "FeatureInputs list must be non-null and non-empty".into(),
                        )
                    })?
                    .0,
            )?
        };
        // Collectors.toMap rejects duplicate logical names even when the raw
        // FeatureInput spellings were distinct. Do this only after header merge.
        let map = e.new_object("java/util/HashMap", "()V", &[])?;
        for ((header, _), source) in headers.iter().zip(&self.sources) {
            let key = e.new_string(&source.name)?;
            let previous = e
                .call_method(
                    &map,
                    "putIfAbsent",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into(), header.into()],
                )?
                .l()?;
            if !previous.is_null() {
                return Err(duplicateKeyException(e, &source.name, &previous, header)?);
            }
        }
        self.samples = crate::vcf_utils::getSortedSampleSet(
            e,
            &map,
            Some(crate::gatk_variant_context_utils::GenotypeMergeType::REQUIRE_UNIQUE),
        )?;
        self.dictionary = dictionary(e, &self.header)?;
        if self.dictionary.is_null() && self.sources.len() > 1 {
            return Err(Failure(2,"No sequence dictionary was found for any input. When using multiple inputs, at least one input must have a sequence dictionary, or an index from which a sequence dictionary can be derived.".into()));
        }
        Ok(())
    }

    fn validateAllSequenceDictionaries(
        &self,
        e: &mut JNIEnv,
        headers: &[(JObject, JObject)],
    ) -> HtsResult<()> {
        let mut seen = HashMap::new();
        let mut dictionaries: Vec<Vec<(String, i32)>> = Vec::new();
        for (i, (_, dict)) in headers.iter().enumerate() {
            if dict.is_null() {
                crate::logging_utils::log(e,"org.broadinstitute.hellbender.engine.MultiVariantDataSource","warn",&format!("A sequence dictionary is required for each input when using multiple inputs, and one could not be obtained for feature input: {}. The input may not exist or may not have a valid header",self.sources[i].name))?;
                dictionaries.push(vec![]);
                continue;
            }
            let seqs = get_sequences(e, dict)?;
            for (name, len) in &seqs {
                let (other, prev) = *seen.entry(name.clone()).or_insert((i, *len));
                // SequenceDictionaryUtils.sequenceRecordsAreEquivalent accepts unknown length.
                if prev != 0 && *len != 0 && prev != *len {
                    let a = &self.sources[i].name;
                    let b = &self.sources[other].name;
                    let names = |d: &[(String, i32)]| {
                        d.iter()
                            .map(|(n, _)| n.as_str())
                            .collect::<Vec<_>>()
                            .join(", ")
                    };
                    return Err(Failure(2,format!("Input files {a} and {b} have incompatible contigs: Incompatible sequences found ({name}: {len}) and ({name}: {prev}).\n  {a} contigs = [{}]\n  {b} contigs = [{}]",names(&seqs),names(&dictionaries[other]))));
                }
            }
            dictionaries.push(seqs);
        }
        Ok(())
    }
    pub(crate) fn requireIndex(&self) -> HtsResult<()> {
        if let Some(s) = self.sources.iter().find(|s| !s.supportsRandomAccess) {
            return Err(Failure(2,format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",s.name)));
        }
        Ok(())
    }
    fn iterator<'a>(
        &self,
        e: &mut JNIEnv<'a>,
        iv: Option<&SimpleInterval>,
    ) -> HtsResult<JObject<'a>> {
        let list = e.new_object("java/util/ArrayList", "()V", &[])?;
        for source in &self.sources {
            let reader = source.reader.as_obj();
            let iter = if let Some(iv) = iv {
                let chr = e.new_string(iv.getContig())?;
                e.call_method(
                    reader,
                    "query",
                    "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
                    &[(&chr).into(), iv.getStart().into(), iv.getEnd().into()],
                )?
                .l()?
            } else {
                e.call_method(
                    reader,
                    "iterator",
                    "()Lhtsjdk/tribble/CloseableTribbleIterator;",
                    &[],
                )?
                .l()?
            };
            if self.sources.len() == 1 {
                return Ok(iter);
            }
            e.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&iter).into()])?;
        }
        let order = e.new_object(
            "htsjdk/variant/variantcontext/VariantContextComparator",
            "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
            &[(&self.dictionary).into()],
        )?;
        Ok(e.new_object(
            "htsjdk/samtools/util/MergingIterator",
            "(Ljava/util/Comparator;Ljava/util/Collection;)V",
            &[(&order).into(), (&list).into()],
        )?)
    }
    pub(crate) fn traverse(
        &self,
        e: &mut JNIEnv,
        intervals: Option<&[SimpleInterval]>,
        walker: &mut impl VariantWalker,
        mut update: impl FnMut(&mut JNIEnv, &SimpleInterval) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut previous = None;
        for iv in intervals
            .into_iter()
            .flatten()
            .map(Some)
            .chain(intervals.is_none().then_some(None))
        {
            e.with_local_frame(32, |e| -> HtsResult<()> {
                let iter = self.iterator(e, iv)?;
                let result = crate::multi_variant_walker::traverseInterval(
                    walker,
                    e,
                    &iter,
                    previous,
                    &mut update,
                )
                .map_err(|err| pending(e, err));
                result.and(
                    e.call_method(iter, "close", "()V", &[])
                        .map(|_| ())
                        .map_err(|x| pending(e, x.into())),
                )
            })?;
            previous = iv;
        }
        Ok(())
    }
    pub(crate) fn close(self, e: &mut JNIEnv) -> HtsResult<()> {
        let mut result = Ok(());
        for s in self.sources {
            result = result.and(
                e.call_method(s.reader.as_obj(), "close", "()V", &[])
                    .map(|_| ())
                    .map_err(|x| pending(e, x.into())),
            );
        }
        result
    }
}

fn duplicateKeyException(
    e: &mut JNIEnv,
    name: &str,
    first: &JObject,
    second: &JObject,
) -> HtsResult<Failure> {
    use crate::{java_stack_trace::Site, reference_types::text};
    let mut err=Failure(3,format!("java.lang.IllegalStateException: Duplicate key {name} (attempted merging values {} and {})",text(e,first,"toString")?,text(e,second,"toString")?));
    const SOURCE: &str = "org.broadinstitute.hellbender.engine.MultiVariantDataSource";
    for site in [
        Site::java_base(
            "java.util.stream.Collectors",
            "duplicateKeyException",
            "Collectors.java",
            135,
        ),
        Site::java_base(
            "java.util.stream.Collectors",
            "lambda$uniqKeysMapAccumulator$1",
            "Collectors.java",
            182,
        ),
        Site::java_base(
            "java.util.stream.ReduceOps$3ReducingSink",
            "accept",
            "ReduceOps.java",
            169,
        ),
        Site::java_base(
            "java.util.ArrayList$ArrayListSpliterator",
            "forEachRemaining",
            "ArrayList.java",
            1625,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "copyInto",
            "AbstractPipeline.java",
            509,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "wrapAndCopyInto",
            "AbstractPipeline.java",
            499,
        ),
        Site::java_base(
            "java.util.stream.ReduceOps$ReduceOp",
            "evaluateSequential",
            "ReduceOps.java",
            921,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "evaluate",
            "AbstractPipeline.java",
            234,
        ),
        Site::java_base(
            "java.util.stream.ReferencePipeline",
            "collect",
            "ReferencePipeline.java",
            682,
        ),
        Site::new(
            SOURCE,
            "getSortedSamples",
            "MultiVariantDataSource.java",
            240,
        ),
        Site::new(SOURCE, "<init>", "MultiVariantDataSource.java", 105),
    ]
    .into_iter()
    .chain(crate::multi_variant_walker::initializationCallers(100))
    {
        err = site.native(err);
    }
    Ok(err)
}
