//! Locatable formatting and contig-bound clipping from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::simple_interval::{IntervalError, Locatable, SimpleInterval};

pub fn locatableToString(interval: Option<&dyn Locatable>) -> Result<String, IntervalError> {
    let interval = interval.ok_or_else(IntervalError::null)?;
    Ok(format!(
        "{}:{}-{}",
        interval.getContig().unwrap_or("null"),
        interval.getStart(),
        interval.getEnd()
    ))
}

pub fn trimIntervalToContig(
    contig: Option<&str>,
    start: i32,
    stop: i32,
    contig_length: i32,
) -> Result<Option<SimpleInterval>, IntervalError> {
    let contig = contig.ok_or_else(IntervalError::null)?;
    if contig_length < 1 {
        return Err(IntervalError::invalid(format!(
            "contigLength should be at least 1 but was {contig_length}"
        )));
    }
    let bounded_start = start.max(1);
    let bounded_stop = stop.min(contig_length);
    if bounded_start > contig_length || bounded_stop < 1 {
        Ok(None)
    } else {
        SimpleInterval::new(Some(contig), bounded_start, bounded_stop).map(Some)
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) use selection::{
    equateIntervals, getResolvedIntervals, loadIntervals, parseIntervalArguments,
    sortAndMergeIntervals,
};

#[cfg(feature = "htsjdk-jni")]
mod selection {
    use crate::genome_loc::GenomeLoc;

    use crate::genome_loc_parser::{createPaddedGenomeLoc, parseGenomeLoc};
    use crate::reference_types::{
        exists, hts_path, nio, pending, text, Failure, HtsResult as Result,
    };
    use jni::{
        objects::{JObject, JValue},
        JNIEnv,
    };
    use std::io::{BufRead, BufReader};
    use crate::java_stack_trace::{CallerScope, Site};

    const fn site(method: &'static str, line: i32) -> Site {
        Site::new("org.broadinstitute.hellbender.utils.IntervalUtils", method, "IntervalUtils.java", line)
    }

    fn contig(env: &mut JNIEnv, dict: &JObject, name: &str) -> Result<Option<GenomeLoc>> {
        let name = env.new_string(name)?;
        let rec = env
            .call_method(
                dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&name).into()],
            )?
            .l()?;
        if rec.is_null() {
            return Ok(None);
        }
        let index = env.call_method(&rec, "getSequenceIndex", "()I", &[])?.i()?;
        let length = env
            .call_method(&rec, "getSequenceLength", "()I", &[])?
            .i()?;
        Ok(Some(GenomeLoc {
            index,
            start: 1,
            stop: length,
            length,
        }))
    }
    pub(crate) fn getResolvedIntervals(
        env: &mut JNIEnv,
        value: &str,
        dict: &JObject,
    ) -> Result<Vec<GenomeLoc>> {
        use crate::simple_interval::{IntervalError, SimpleInterval};
        let malformed = |e: IntervalError| {
            Failure(2, format!("Badly formed genome unclippedLoc: Failed to parse Genome Location string: {value}: {}", e.message))
        };
        let mut found = Vec::new();
        if let Some(loc) = contig(env, dict, value)? {
            SimpleInterval::validatePositions(Some(value), 1, loc.length).map_err(malformed)?;
            found.push(loc);
        }
        if let Some((name, bounds)) = value.rsplit_once(':') {
            if let Some(loc) = contig(env, dict, name)? {
                let num = |s: &str| SimpleInterval::parsePositionThrowOnFailure(Some(s));
                let range = if let Some(start) = bounds.strip_suffix('+') {
                    num(start).map(|start| (start, loc.length))
                } else if let Some((start, end)) = bounds.rsplit_once('-') {
                    num(start).and_then(|start| num(end).map(|end| (start, end)))
                } else {
                    num(bounds).map(|n| (n, n))
                };
                match range.and_then(|(start, stop)| {
                    SimpleInterval::validatePositions(Some(name), start, stop)?;
                    Ok(GenomeLoc { start, stop, ..loc })
                }) {
                    Ok(interval) => found.push(interval),
                    Err(error) if found.is_empty() => return Err(malformed(error)),
                    Err(_) => {}
                }
            }
        }
        Ok(found)
    }

    fn featureFileToIntervals(
        env: &mut JNIEnv,
        dict: &JObject,
        uri: &str,
        raw: &str,
        absolute: &str,
        codec: &JObject,
        log_codec: bool,
    ) -> Result<Vec<GenomeLoc>> {
        let path = env.new_string(uri)?;
        let reader=env.call_static_method("htsjdk/tribble/AbstractFeatureReader","getFeatureReader","(Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;Z)Lhtsjdk/tribble/AbstractFeatureReader;",&[(&path).into(),codec.into(),JValue::Bool(0)])
        .map_err(|e|pending(env,Failure(2,e.to_string())))?.l()?;
        let result = (|| -> Result<_> {
            let ext = env.call_static_method("htsjdk/samtools/util/IOUtil","hasBlockCompressedExtension","(Ljava/lang/String;)Z",&[(&path).into()])?.z()?;
            if ext && !env.call_method(&reader,"hasIndex","()Z",&[])?.z()? {
                return Err(Failure(2,format!("An index is required but was not found for file {raw}:{absolute}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
            }
            let iter = env
                .call_method(
                    &reader,
                    "iterator",
                    "()Lhtsjdk/tribble/CloseableTribbleIterator;",
                    &[],
                )?
                .l()?;
            use crate::mru_caching_sam_sequence_dictionary::{
                MRUCachingSAMSequenceDictionary, SequenceKey,
            };
            use jni::objects::JString;
            use jni::signature::{Primitive, ReturnType};
            if iter.is_null() {
                return Err(jni::errors::Error::NullPtr("call_method obj argument").into());
            }
            let iterator = env.find_class("java/util/Iterator")?;
            let locatable = env.find_class("htsjdk/samtools/util/Locatable")?;
            let has_next = env.get_method_id(&iterator, "hasNext", "()Z")?;
            let next = env.get_method_id(&iterator, "next", "()Ljava/lang/Object;")?;
            let get_contig = env.get_method_id(&locatable, "getContig", "()Ljava/lang/String;")?;
            let get_start = env.get_method_id(&locatable, "getStart", "()I")?;
            let get_end = env.get_method_id(&locatable, "getEnd", "()I")?;
            let get_length = env.get_method_id(
                "htsjdk/samtools/SAMSequenceRecord",
                "getSequenceLength",
                "()I",
            )?;
            const INT: ReturnType = ReturnType::Primitive(Primitive::Int);
            const BOOLEAN: ReturnType = ReturnType::Primitive(Primitive::Boolean);
            let mut records = MRUCachingSAMSequenceDictionary::new(env, dict)?;
            let mut values = Vec::new();
            // The iterator and its features implement the interfaces used to resolve these IDs.
            while unsafe { env.call_method_unchecked(&iter, has_next, BOOLEAN, &[]) }?.z()? {
                let region = env.with_local_frame(12, |env| -> Result<_> {
                    let feature =
                        unsafe { env.call_method_unchecked(&iter, next, ReturnType::Object, &[]) }?.l()?;
                    if feature.is_null() {
                        return Err(jni::errors::Error::NullPtr("call_method obj argument").into());
                    }
                    let name = unsafe {
                        env.call_method_unchecked(&feature, get_contig, ReturnType::Object, &[])
                    }?
                    .l()?;
                    if name.is_null() {
                        return Err(jni::errors::Error::NullPtr("get_object_class").into());
                    }
                    let name = JString::from(name);
                    let key = SequenceKey::Contig(&name);
                    if !records.isCached(env, key)? {
                        if !records.hasContig(env, &name)? {
                            let label: String = env.get_string(&name)?.into();
                            return Err(Failure(2, format!("Unknown contig: {label}")));
                        }
                        records.getSequence(env, key)?;
                    }
                    let (rec, index) = records
                        .cached_record()
                        .ok_or_else(|| Failure(3, "null sequence record".into()))?;
                    let length = unsafe { env.call_method_unchecked(rec, get_length, INT, &[]) }?.i()?;
                    let start = unsafe { env.call_method_unchecked(&feature, get_start, INT, &[]) }?.i()?;
                    let stop = unsafe { env.call_method_unchecked(&feature, get_end, INT, &[]) }?.i()?;
                    if start < 1 || stop < start || (length != 0 && stop > length) {
                        return Err(Failure(2, "Feature is outside its reference contig".into()));
                    }
                    Ok(GenomeLoc {
                        start,
                        stop,
                        index,
                        length,
                    })
                })?;
                values.push(region);
            }
            env.call_method(iter, "close", "()V", &[])?;
            Ok(values)
        })()
        .map_err(|e| pending(env, e));
        let stats = (|| -> Result<()> {
            if log_codec {
                let logger = crate::logging_utils::getLogger(env, "org.broadinstitute.hellbender.engine.FeatureDataSource")?;
                if env.call_method(logger, "isDebugEnabled", "()Z", &[])?.z()? {
                    // A full sequential iteration never queries the lookahead cache.
                    let input = crate::feature_input::FeatureInput::named(raw, raw);
                    crate::feature_data_source::logCacheOnClose(env, input, Default::default())?;
                }
            }
            Ok(())
        })().map_err(|e| pending(env, e));
        let close = env
            .call_method(reader, "close", "()V", &[])
            .map_err(|e| pending(env, e.into()));
        let value = result?;
        stats?;
        close?;
        Ok(value)
    }

    pub(crate) fn parseIntervalArguments(
        env: &mut JNIEnv,
        dict: &JObject,
        value: &str,
        log_codec: bool,
    ) -> Result<Vec<GenomeLoc>> {
        if value.contains(';') {
            return Err(Failure(
                1,
                format!("Argument -L {value} has a bad value: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead."),
            ));
        }
        let path = if value.starts_with("file:") || value.contains("://") {
            let local = hts_path(env, value)?;
            nio(env, &local)?
        } else {
            let raw = env.new_string(value)?;
            let local =
                env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&raw).into()])?;
            env.call_method(local, "toPath", "()Ljava/nio/file/Path;", &[])?
                .l()?
        };
        let file = exists(env, &path)?;
        let lower = value.to_ascii_lowercase();
        if file {
            let path_uri = env
                .call_method(&path, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            let uri = text(env, &path_uri, "toString")?;
            let source = env.new_string(&uri)?;
            for name in [
                "htsjdk/tribble/bed/BEDCodec",
                "htsjdk/tribble/IntervalList/IntervalListCodec",
                "htsjdk/variant/vcf/VCFCodec",
                "htsjdk/variant/vcf/VCF3Codec",
                "htsjdk/variant/bcf2/BCF2Codec",
            ] {
                let codec = env.new_object(name, "()V", &[])?;
                if env
                    .call_method(
                        &codec,
                        "canDecode",
                        "(Ljava/lang/String;)Z",
                        &[(&source).into()],
                    )?
                    .z()?
                {
                    if log_codec {
                        let short = name.rsplit('/').next().unwrap_or(name);
                        crate::command_line_program::toolInfo(
                            env, "org.broadinstitute.hellbender.engine.FeatureManager",
                            &format!("Using codec {short} to read file {uri}"),
                        )?;
                    }
                    let full = env
                        .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                        .l()?;
                    let absolute = text(env, &full, "toString")?;
                    return featureFileToIntervals(env, dict, &uri, value, &absolute, &codec, log_codec);
                }
            }
        }
        if !file
            && [".list", ".intervals"]
                .iter()
                .any(|ext| lower.ends_with(ext))
        {
            let uri = env
                .call_method(&path, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            let uri = text(env, &uri, "toString")?;
            return Err(Failure(
                2,
                format!("Couldn't read file {uri}. Error was: The interval file does not exist."),
            ));
        }
        if lower.ends_with(".list") || lower.ends_with(".intervals") {
            let file_name = text(env, &path, "toString")?;
            let input = std::fs::File::open(&file_name).map_err(|e| Failure(2, e.to_string()))?;
            let _caller = CallerScope::enter(&[
                site("parseIntervalArguments", 326),
                site("gatkIntervalFileToList", 384),
            ]);
            let mut regions = Vec::new();
            for raw in BufReader::new(input).lines() {
                let raw = raw.map_err(|e| Failure(2, e.to_string()))?;
                let raw = raw.trim_matches(|ch| ch <= ' ');
                if !raw.is_empty() {
                    regions.push(env.with_local_frame(12, |env| parseGenomeLoc(env, raw, dict))?);
                }
            }
            if regions.is_empty() {
                let uri = env
                    .call_method(&path, "toUri", "()Ljava/net/URI;", &[])?
                    .l()?;
                let uri = text(env, &uri, "toString")?;
                return Err(Failure(
                    2,
                    format!("File {uri} is malformed: It contains no intervals."),
                ));
            }
            Ok(regions)
        } else if std::path::Path::new(value).exists() {
            let full = env
                .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                .l()?;
            let full = text(env, &full, "toString")?;
            Err(Failure(2, format!(
                concat!("Couldn't read file {0}. Error was: The file {0} exists, but does not contain Features ",
                        "(ie., is not in a supported Feature file format such as vcf, bcf, bed, or interval_list), ",
                        "and does not have one of the supported interval file extensions ([.list, .intervals]). ",
                        "Please rename your file with the appropriate extension. If {0} is NOT supposed to be a file, ",
                        "please move or rename the file at location {1}"), value, full)))
        } else {
            let _caller = CallerScope::enter(&[site("parseIntervalArguments", 340)]);
            Ok(vec![parseGenomeLoc(env, value, dict)?])
        }
    }

    fn mergeListsBySetOperator(
        mut new: Vec<GenomeLoc>,
        mut prior: Vec<GenomeLoc>,
        intersection: bool,
    ) -> Result<Vec<GenomeLoc>> {
        if new.is_empty() {
            return Ok(prior);
        }
        if prior.is_empty() {
            return Ok(new);
        }
        if !intersection {
            new.append(&mut prior);
            return Ok(new);
        }
        let mut out = Vec::new();
        let (mut i, mut j) = (0, 0);
        while i < new.len() && j < prior.len() {
            let (a, b) = (new[i], prior[j]);
            if b.isBefore(a) {
                j += 1;
            } else if a.isBefore(b) {
                i += 1;
            } else {
                out.push(a.intersect(b));
                if a.stop < b.stop {
                    i += 1;
                } else {
                    j += 1;
                }
            }
        }
        if out.is_empty() {
            return Err(Failure(
                1,
                "The specified intervals had an empty intersection".into(),
            ));
        }
        Ok(out)
    }
    pub(crate) fn sortAndMergeIntervals(
        mut locs: Vec<GenomeLoc>,
        abutting: bool,
    ) -> Vec<GenomeLoc> {
        locs.sort_unstable();
        let mut out: Vec<GenomeLoc> = Vec::with_capacity(locs.len());
        for loc in locs {
            if let Some(last) = out.last_mut() {
                if last.index == loc.index
                    && i64::from(loc.start) <= i64::from(last.stop) + i64::from(abutting)
                {
                    last.stop = last.stop.max(loc.stop);
                    continue;
                }
            }
            out.push(loc);
        }
        out
    }
    pub(crate) fn equateIntervals(
        master: Vec<GenomeLoc>,
        test: Vec<GenomeLoc>,
        mut render: impl FnMut(GenomeLoc) -> Result<String>,
    ) -> Result<Option<String>> {
        // The Java iterator consumes a test head even if it covers more bases than the master.
        let mut master = std::collections::VecDeque::from(master);
        let mut test = test.into_iter();
        while let Some(master_head) = master.pop_front() {
            let test_head = test
                .next()
                .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
            if !test_head.overlapsP(master_head) {
                return Ok(Some(format!(
                    "Incompatible locs detected masterHead={}, testHead={}",
                    render(master_head)?,
                    render(test_head)?
                )));
            }
            for part in master_head.subtract(test_head) {
                master.push_front(part);
            }
        }
        test.next()
            .map(|head| {
                Ok(format!(
                    "Remaining elements found in test: first={}",
                    render(head)?
                ))
            })
            .transpose()
    }

    // When padding clips a location completely, GATK passes a null GenomeLoc to
    // Collections.sort and then mergeIntervalLocations. Run the same JDK sort with
    // Comparable proxies for the remaining GenomeLoc values. A bound Integer.compare
    // on sorted genomic ranks implements compareTo. UNMAPPED sorts above even null;
    // every other GenomeLoc tries to access the null argument's contigIndex.
    fn nullable_padded_intervals(
        env: &mut JNIEnv,
        locations: &[Option<GenomeLoc>],
    ) -> Result<Vec<GenomeLoc>> {
        use jni::objects::JObject;
        const HANDLE: &str = "java/lang/invoke/MethodHandles";
        const MAP: &str = "java/util/IdentityHashMap";
        const COMPARE_NULL: &str = "java.lang.NullPointerException: Cannot read field \"contigIndex\" because \"that\" is null";
        fn method_type<'a>(env: &mut JNIEnv<'a>, descriptor: &str) -> Result<JObject<'a>> {
            let desc = env.new_string(descriptor)?;
            Ok(env
                .call_static_method(
                    "java/lang/invoke/MethodType",
                    "fromMethodDescriptorString",
                    "(Ljava/lang/String;Ljava/lang/ClassLoader;)Ljava/lang/invoke/MethodType;",
                    &[(&desc).into(), (&JObject::null()).into()],
                )?
                .l()?)
        }
        let public = env
            .call_static_method(
                HANDLE,
                "publicLookup",
                "()Ljava/lang/invoke/MethodHandles$Lookup;",
                &[],
            )?
            .l()?;
        let integer = env.find_class("java/lang/Integer")?;
        let name = env.new_string("compare")?;
        let signature = method_type(env, "(II)I")?;
        let compare = env.call_method(&public,"findStatic",
            "(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
            &[(&integer).into(), (&name).into(), (&signature).into()])?.l()?;
        let mut ranks: Vec<_> = locations.iter().flatten().copied().collect();
        ranks.sort_unstable();
        ranks.dedup();
        let instances =
            env.new_object_array(ranks.len() as i32, "java/lang/Comparable", JObject::null())?;
        let comparable = env.find_class("java/lang/Comparable")?;
        let map_class = env.find_class(MAP)?;
        let get = env.new_string("get")?;
        let signature = method_type(env, "(Ljava/lang/Object;)Ljava/lang/Object;")?;
        let get = env.call_method(&public, "findVirtual", "(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;", &[(&map_class).into(), (&get).into(), (&signature).into()])?.l()?;
        let signature = method_type(env, "(Ljava/lang/Object;)I")?;
        let regular = env.new_object(MAP, "()V", &[])?;
        let unmapped = env.new_object(MAP, "()V", &[])?;
        let minus_one = env
            .call_static_method(
                &integer,
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[(-1).into()],
            )?
            .l()?;
        // obj->int will reject the marker only on a mapped GenomeLoc compared with null.
        let marker = env.new_string("null GenomeLoc")?;
        for (map, null_value) in [(&regular, marker.as_ref()), (&unmapped, &minus_one)] {
            env.call_method(
                map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&JObject::null()).into(), null_value.into()],
            )?;
        }
        let mut filters = Vec::new();
        for map in [&regular, &unmapped] {
            let bound = env
                .call_method(
                    &get,
                    "bindTo",
                    "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
                    &[map.into()],
                )?
                .l()?;
            let lookup = env
                .call_method(
                    bound,
                    "asType",
                    "(Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
                    &[(&signature).into()],
                )?
                .l()?;
            filters.push(env.new_object_array(1, "java/lang/invoke/MethodHandle", lookup)?);
        }
        for (i, region) in ranks.iter().enumerate() {
            env.with_local_frame(16, |env| -> Result<()> {
                let rank = env.call_static_method(&integer,"valueOf","(I)Ljava/lang/Integer;", &[(i as i32).into()])?.l()?;
                let args = env.new_object_array(1,"java/lang/Object",&rank)?;
                let bound = env.call_static_method(HANDLE,"insertArguments","(Ljava/lang/invoke/MethodHandle;I[Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;", &[(&compare).into(),0.into(),(&args).into()])?.l()?;
                let lookup = &filters[usize::from(*region == GenomeLoc::UNMAPPED)];
                let target = env.call_static_method(HANDLE,"filterArguments","(Ljava/lang/invoke/MethodHandle;I[Ljava/lang/invoke/MethodHandle;)Ljava/lang/invoke/MethodHandle;", &[(&bound).into(),0.into(),lookup.into()])?.l()?;
                let proxy = env.call_static_method("java/lang/invoke/MethodHandleProxies","asInterfaceInstance","(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;", &[(&comparable).into(),(&target).into()])?.l()?;
                for map in [&regular,&unmapped] {
                    env.call_method(map,"put","(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;", &[(&proxy).into(),(&rank).into()])?;
                }
                env.set_object_array_element(&instances,i as i32,proxy)?;
                Ok(())
            })?;
        }
        let list = env.new_object(
            "java/util/ArrayList",
            "(I)V",
            &[(locations.len() as i32).into()],
        )?;
        for loc in locations {
            let proxy = match loc {
                Some(value) => env.get_object_array_element(
                    &instances,
                    ranks.binary_search(value).expect("known interval") as i32,
                )?,
                None => JObject::null(),
            };
            env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&proxy).into()])?;
            env.delete_local_ref(proxy)?;
        }
        if let Err(e) = env.call_static_method(
            "java/util/Collections",
            "sort",
            "(Ljava/util/List;)V",
            &[(&list).into()],
        ) {
            if !env.exception_check()? {
                return Err(e.into());
            }
            let ex = env.exception_occurred()?;
            env.exception_clear()?;
            let message = if env.is_instance_of(&ex, "java/lang/ClassCastException")? {
                COMPARE_NULL.to_owned()
            } else {
                text(env, &ex, "toString")?
            };
            return Err(Failure(3, message));
        }
        // In a list of at least two, a null also fails the first merge that touches it.
        let first = env
            .call_method(&list, "get", "(I)Ljava/lang/Object;", &[0.into()])?
            .l()?;
        let message = if first.is_null() {
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.GenomeLoc.overlapsP(org.broadinstitute.hellbender.utils.GenomeLoc)\" because \"prev\" is null"
        } else {
            COMPARE_NULL
        };
        Err(Failure(3, message.into()))
    }

    fn getIntervalsWithFlanks(
        env: &mut JNIEnv,
        locs: Vec<GenomeLoc>,
        padding: i32,
    ) -> Result<Vec<GenomeLoc>> {
        let padded: Vec<_> = locs
            .into_iter()
            .map(|l| createPaddedGenomeLoc(l, padding))
            .collect();
        if padded.len() > 1 && padded.iter().any(Option::is_none) {
            return nullable_padded_intervals(env, &padded);
        }
        Ok(sortAndMergeIntervals(
            padded.into_iter().flatten().collect(),
            true,
        ))
    }
    pub(crate) fn loadIntervals<S: crate::interval_argument_collection::IntervalString>(
        env: &mut JNIEnv,
        vals: &[S],
        dict: &JObject,
        intersection: bool,
        merge: bool,
        padding: i32,
    ) -> Result<Vec<GenomeLoc>> {
        let _caller = CallerScope::enter(&[site("loadIntervals", 239)]);
        let mut all = vec![];
        for value in vals {
            let value = value.as_interval_string().ok_or_else(|| {
                let error = Failure(
                    3,
                    "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
                );
                let error = crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                )
                .native(error);
                let error = crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    631,
                )
                .native(error);
                crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.utils.IntervalUtils",
                    "loadIntervals",
                    "IntervalUtils.java",
                    238,
                )
                .native(error)
            })?;
            let mut locs =
                env.with_local_frame(24, |env| parseIntervalArguments(env, dict, value, false))?;
            if padding > 0 {
                locs = getIntervalsWithFlanks(env, locs, padding)?;
            }
            all = mergeListsBySetOperator(locs, all, intersection)?;
        }
        Ok(sortAndMergeIntervals(all, merge))
    }
}

#[cfg(feature = "htsjdk-jni")]
pub fn getSpanningIntervals(
    env: &mut jni::JNIEnv,
    locations: &[SimpleInterval],
    sequenceDictionary: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<Vec<SimpleInterval>> {
    use crate::reference_types::Failure;
    let mut groups = std::collections::HashMap::new();
    for loc in locations {
        let bounds = groups
            .entry(loc.getContig())
            .or_insert((loc.getStart(), loc.getEnd()));
        bounds.0 = bounds.0.min(loc.getStart());
        bounds.1 = bounds.1.max(loc.getEnd());
    }
    let mut ordered = Vec::with_capacity(groups.len());
    let sort = groups.len() > 1;
    for (contig, (start, end)) in groups {
        // The release comparator is not called on a single group.
        let index = if sort {
            let name = env.new_string(contig)?;
            let name = env.auto_local(name);
            let index = env
                .call_method(
                    sequenceDictionary,
                    "getSequenceIndex",
                    "(Ljava/lang/String;)I",
                    &[(&**name).into()],
                )?
                .i()?;
            if index == -1 {
                return Err(Failure(3,"java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
            }
            index
        } else {
            0
        };
        let interval =
            SimpleInterval::new(Some(contig), start, end).map_err(|e| Failure(3, e.to_string()))?;
        ordered.push((index, interval));
    }
    ordered.sort_by_key(|(i, loc)| (*i, loc.getStart(), loc.getEnd()));
    Ok(ordered.into_iter().map(|(_, loc)| loc).collect())
}
