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
        let mut found = Vec::new();
        if let Some(loc) = contig(env, dict, value)? {
            found.push(loc);
        }
        if let Some((name, bounds)) = value.rsplit_once(':') {
            if let Some(loc) = contig(env, dict, name)? {
                let num = |s: &str| s.replace(',', "").parse::<i32>().ok();
                let range = if let Some(x) = bounds.strip_suffix('+') {
                    num(x).map(|start| (start, loc.length))
                } else if let Some((start, stop)) = bounds.rsplit_once('-') {
                    num(start).zip(num(stop))
                } else {
                    num(bounds).map(|n| (n, n))
                };
                if let Some((start, stop)) = range.filter(|(a, b)| *a > 0 && b >= a) {
                    found.push(GenomeLoc { start, stop, ..loc });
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
            let mut values = Vec::new();
            while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
                let region = env.with_local_frame(12, |env| -> Result<_> {
                    let f = env
                        .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    let name = text(env, &f, "getContig")?;
                    let base = contig(env, dict, &name)?
                        .ok_or_else(|| Failure(2, format!("Unknown contig: {name}")))?;
                    let start = env.call_method(&f, "getStart", "()I", &[])?.i()?;
                    let stop = env.call_method(&f, "getEnd", "()I", &[])?.i()?;
                    if start < 1 || stop < start || stop > base.length {
                        return Err(Failure(2, "Feature is outside its reference contig".into()));
                    }
                    Ok(GenomeLoc {
                        start,
                        stop,
                        ..base
                    })
                })?;
                values.push(region);
            }
            env.call_method(iter, "close", "()V", &[])?;
            Ok(values)
        })()
        .map_err(|e| pending(env, e));
        let close = env
            .call_method(reader, "close", "()V", &[])
            .map_err(|e| pending(env, e.into()));
        let value = result?;
        close?;
        Ok(value)
    }

    pub(crate) fn parseIntervalArguments(
        env: &mut JNIEnv,
        dict: &JObject,
        value: &str,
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
                    let full = env
                        .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                        .l()?;
                    let absolute = text(env, &full, "toString")?;
                    return featureFileToIntervals(env, dict, &uri, value, &absolute, &codec);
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

    fn getIntervalsWithFlanks(locs: Vec<GenomeLoc>, padding: i32) -> Result<Vec<GenomeLoc>> {
        let padded = locs
            .into_iter()
            .map(|l| createPaddedGenomeLoc(l, padding))
            .collect::<Result<Vec<_>>>()?;
        Ok(sortAndMergeIntervals(padded, true))
    }
    pub(crate) fn loadIntervals(
        env: &mut JNIEnv,
        vals: &[String],
        dict: &JObject,
        intersection: bool,
        merge: bool,
        padding: i32,
    ) -> Result<Vec<GenomeLoc>> {
        let mut all = vec![];
        for value in vals {
            let mut locs =
                env.with_local_frame(24, |env| parseIntervalArguments(env, dict, value))?;
            if padding > 0 {
                locs = getIntervalsWithFlanks(locs, padding)?;
            }
            all = mergeListsBySetOperator(locs, all, intersection)?;
        }
        Ok(sortAndMergeIntervals(all, merge))
    }
}
