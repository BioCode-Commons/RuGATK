//! CRAM metadata only. No reads or reference bases are decoded.
use super::*;
use crate::reference_types::text;
use hts_analyzer::{asString, forEach, wrap, IO};
use jni::objects::JObjectArray;
use std::collections::HashMap;

const CONTAINER: &str = "htsjdk/samtools/cram/structure/Container";
const ITF8: &str = "htsjdk/samtools/cram/io/ITF8";
const ENCODING_ID: &str = "htsjdk/samtools/cram/structure/EncodingID";
pub(super) fn site(method: &'static str, n: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.filediagnostics.CRAMAnalyzer",
        method,
        "CRAMAnalyzer.java",
        n,
    )
}

struct Series {
    canonical: String,
    label: String,
}
type SeriesById = HashMap<i32, Series>;
struct CRAMAnalyzer<'a, 'j> {
    fos: &'a JObject<'j>,
    recordCount: i64,
    coreBlocksDataSize: i64,
    externalDataSeriesDataSizes: Vec<(String, i64)>,
    externalTagDataSizes: Vec<(i32, i64)>,
}
fn object<'j>(
    env: &mut JNIEnv<'j>,
    obj: &JObject,
    name: &str,
    signature: &str,
) -> HtsResult<JObject<'j>> {
    Ok(env.call_method(obj, name, signature, &[])?.l()?)
}
fn int(env: &mut JNIEnv, obj: &JObject, name: &str) -> HtsResult<i32> {
    Ok(env.call_method(obj, name, "()I", &[])?.i()?)
}
fn merge<T: PartialEq>(entries: &mut Vec<(T, i64)>, key: T, increment: i32) {
    if let Some((_, value)) = entries.iter_mut().find(|(k, _)| *k == key) {
        *value = value.wrapping_add(i64::from(increment));
    } else {
        entries.push((key, i64::from(increment)));
    }
}
pub(super) fn doAnalysis(
    env: &mut JNIEnv,
    input: &JObject,
    fos: &JObject,
    countLimit: i64,
) -> HtsResult<()> {
    let mut analyzer = CRAMAnalyzer {
        fos,
        recordCount: 0,
        coreBlocksDataSize: 0,
        externalDataSeriesDataSizes: Vec::new(),
        externalTagDataSizes: Vec::new(),
    };
    let at = |n| site("doAnalysis", n);
    let result = (|| {
        let path = crate::gatk_path::toPath(env, input).at(env, at(69))?;
        let stream = env
            .new_object(
                "htsjdk/samtools/seekablestream/SeekablePathStream",
                "(Ljava/nio/file/Path;)V",
                &[(&path).into()],
            )
            .at(env, at(69))?;
        crate::java_stack_trace::with_close(env, &stream, (at(80), at(69)), |env| {
            let version = analyzer
                .analyzeCRAMHeader(env, &stream, input)
                .at(env, at(70))?;
            let mut count = 0i32;
            while i64::from(count) < countLimit {
                let eof = env.with_local_frame(64, |env| -> HtsResult<bool> {
                    let offset = env
                        .call_method(&stream, "position", "()J", &[])
                        .at(env, at(73))?
                        .j()?;
                    let container = env
                        .new_object(
                            CONTAINER,
                            "(Lhtsjdk/samtools/cram/common/CRAMVersion;Ljava/io/InputStream;J)V",
                            &[(&version).into(), (&stream).into(), offset.into()],
                        )
                        .at(env, at(75))?;
                    count = count.wrapping_add(1);
                    analyzer
                        .analyzeContainer(env, &container, count)
                        .at(env, at(78))
                })?;
                if eof {
                    break;
                }
            }
            Ok(())
        })
    })();
    wrap(env, result, "java/io/IOException", IO, at(82))?;
    analyzer
        .emitln(
            env,
            &format!("\nTotal Record Count: {}", analyzer.recordCount),
        )
        .at(env, at(85))?;
    analyzer.emitDataDistribution(env).at(env, at(86))
}

impl CRAMAnalyzer<'_, '_> {
    fn emitln(&self, env: &mut JNIEnv, line: &str) -> HtsResult<()> {
        hts_analyzer::emitln(env, self.fos, line, site, 57)
    }
    fn analyzeCRAMHeader<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        stream: &JObject,
        input: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let at = |n| site("analyzeCRAMHeader", n);
        let header = env
            .call_static_method(
                "htsjdk/samtools/cram/build/CramIO",
                "readCramHeader",
                "(Ljava/io/InputStream;)Lhtsjdk/samtools/cram/structure/CramHeader;",
                &[stream.into()],
            )
            .at(env, at(94))?
            .l()?;
        let label = asString(env, input)?;
        self.emitln(env, &format!("\nCRAM File: {label}"))
            .at(env, at(95))?;
        let version = object(
            env,
            &header,
            "getCRAMVersion",
            "()Lhtsjdk/samtools/cram/common/CRAMVersion;",
        )?;
        let name = asString(env, &version)?;
        self.emitln(env, &format!("CRAM Version: {name}"))
            .at(env, at(96))?;
        let id = object(env, &header, "getId", "()[B")?;
        let encoder = env
            .call_static_method(
                "java/util/Base64",
                "getEncoder",
                "()Ljava/util/Base64$Encoder;",
                &[],
            )?
            .l()?;
        let encoded = env
            .call_method(
                encoder,
                "encodeToString",
                "([B)Ljava/lang/String;",
                &[(&id).into()],
            )?
            .l()?;
        let encoded = asString(env, &encoded)?;
        self.emitln(env, &format!("CRAM ID Contents: {encoded}"))
            .at(env, at(97))?;
        let raw = object(env, input, "getRawInputString", "()Ljava/lang/String;")?;
        let sam=env.call_static_method(CONTAINER,"readSAMFileHeaderContainer","(Lhtsjdk/samtools/cram/common/CRAMVersion;Ljava/io/InputStream;Ljava/lang/String;)Lhtsjdk/samtools/SAMFileHeader;",&[(&version).into(),stream.into(),(&raw).into()]).at(env,at(99))?.l()?;
        let line = asString(env, &sam)?;
        self.emitln(env, &format!("\n{line}")).at(env, at(100))?;
        let dict = object(
            env,
            &sam,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
        )?;
        let line = asString(env, &dict)?;
        self.emitln(env, &line).at(env, at(102))?;
        let seqs = object(env, &dict, "getSequences", "()Ljava/util/List;")?;
        forEach(env, &seqs, |env, seq| {
            let line = asString(env, seq)?;
            self.emitln(env, &line)
        })
        .at(env, at(103))?;
        Ok(version)
    }
    fn analyzeContainer(
        &mut self,
        env: &mut JNIEnv,
        container: &JObject,
        count: i32,
    ) -> HtsResult<bool> {
        let header = object(
            env,
            container,
            "getContainerHeader",
            "()Lhtsjdk/samtools/cram/structure/ContainerHeader;",
        )?;
        let line = asString(env, &header)?;
        let offset = env
            .call_method(container, "getContainerByteOffset", "()J", &[])?
            .j()?;
        self.emitln(
            env,
            &format!("\n***Container #:{count} {line} byteOffset={offset}"),
        )?;
        if env.call_method(container, "isEOF", "()Z", &[])?.z()? {
            return Ok(true);
        }
        let compression = object(
            env,
            container,
            "getCompressionHeader",
            "()Lhtsjdk/samtools/cram/structure/CompressionHeader;",
        )?;
        let by_id = self.analyzeCompressionHeader(env, &compression)?;
        let slices = object(env, container, "getSlices", "()Ljava/util/List;")?;
        let mut n = 0;
        forEach(env, &slices, |env, slice| {
            n += 1;
            self.analyzeSlice(env, slice, n, &by_id)
        })?;
        Ok(false)
    }
    fn analyzeCompressionHeader(
        &self,
        env: &mut JNIEnv,
        header: &JObject,
    ) -> HtsResult<SeriesById> {
        self.analyzePreservationMap(env, header)?;
        let by_id = self.analyzeDataSeriesEncodingMap(env, header)?;
        self.analyzeTagEncodingMap(env, header)?;
        Ok(by_id)
    }
    fn analyzePreservationMap(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        let reference = env
            .call_method(header, "isReferenceRequired", "()Z", &[])?
            .z()?;
        let names = env
            .call_method(header, "isPreserveReadNames", "()Z", &[])?
            .z()?;
        let delta = env.call_method(header, "isAPDelta", "()Z", &[])?.z()?;
        self.emitln(env,&format!("Requires reference ({reference}); Preserved read names ({names}); APDelta ({delta})"))
    }
    fn analyzeDataSeriesEncodingMap(
        &self,
        env: &mut JNIEnv,
        header: &JObject,
    ) -> HtsResult<SeriesById> {
        let mut by_id = HashMap::new();
        self.emitln(env, "\nData Series Encodings:\n")?;
        let map = object(
            env,
            header,
            "getEncodingMap",
            "()Lhtsjdk/samtools/cram/structure/CompressionHeaderEncodingMap;",
        )?;
        let series = JObjectArray::from(
            env.call_static_method(
                "htsjdk/samtools/cram/structure/DataSeries",
                "values",
                "()[Lhtsjdk/samtools/cram/structure/DataSeries;",
                &[],
            )?
            .l()?,
        );
        for i in 0..env.get_array_length(&series)? {
            env.with_local_frame(24,|env|->HtsResult<()>{
 let ds=env.get_object_array_element(&series,i)?;
 let descriptor=env.call_method(&map,"getEncodingDescriptorForDataSeries","(Lhtsjdk/samtools/cram/structure/DataSeries;)Lhtsjdk/samtools/cram/structure/EncodingDescriptor;",&[(&ds).into()])?.l()?;
 let canonical=text(env,&ds,"getCanonicalName")?;
 let name=text(env,&ds,"name")?;
 let key=format!("DataSeries ({canonical}/{name})");
 if descriptor.is_null(){return self.emitln(env,&format!("{key:<50} not present"));}
 let ty=object(env,&ds,"getType","()Lhtsjdk/samtools/cram/structure/DataSeriesType;")?;
 let (description,content)=encodingDescriptorAsString(env,&ty,&descriptor,true)?;
 if let Some(id)=content{by_id.insert(id,Series{canonical,label:asString(env,&ds)?});}
 self.emitln(env,&format!("{key:<50} {description}"))
 })?;
        }
        Ok(by_id)
    }
    fn analyzeTagEncodingMap(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.emitln(env, "\nTag Encodings:")?;
        let map = object(env, header, "getTagEncodingMap", "()Ljava/util/Map;")?;
        let set = object(env, &map, "entrySet", "()Ljava/util/Set;")?;
        let ty = env
            .get_static_field(
                "htsjdk/samtools/cram/structure/DataSeriesType",
                "BYTE_ARRAY",
                "Lhtsjdk/samtools/cram/structure/DataSeriesType;",
            )?
            .l()?;
        forEach(env, &set, |env, entry| {
            let key = object(env, entry, "getKey", "()Ljava/lang/Object;")?;
            let id = int(env, &key, "intValue")?;
            let descriptor = object(env, entry, "getValue", "()Ljava/lang/Object;")?;
            let tag = decomposeTagNameAndType(env, id)?;
            let key = format!("Content ID/Tag ({id}/{tag})");
            let (description, _) = encodingDescriptorAsString(env, &ty, &descriptor, false)?;
            self.emitln(env, &format!("{key:<50} {description}"))
        })
    }
    fn analyzeSlice(
        &mut self,
        env: &mut JNIEnv,
        slice: &JObject,
        count: i32,
        by_id: &SeriesById,
    ) -> HtsResult<()> {
        let line = asString(env, slice)?;
        self.emitln(env, &format!("\n******Slice #: {count} {line}"))?;
        let header = object(
            env,
            slice,
            "getSliceHeaderBlock",
            "()Lhtsjdk/samtools/cram/structure/block/Block;",
        )?;
        let blocks = object(
            env,
            slice,
            "getSliceBlocks",
            "()Lhtsjdk/samtools/cram/structure/SliceBlocks;",
        )?;
        let core = object(
            env,
            &blocks,
            "getCoreBlock",
            "()Lhtsjdk/samtools/cram/structure/block/Block;",
        )?;
        for (key, block) in [("Header block ", &header), ("Core block ", &core)] {
            let line = asString(env, block)?;
            self.emitln(env, &format!("{key:<50} {line}"))?;
        }
        let embedded = int(env, slice, "getEmbeddedReferenceContentID")?;
        let absent = env
            .get_static_field(
                "htsjdk/samtools/cram/structure/Slice",
                "EMBEDDED_REFERENCE_ABSENT_CONTENT_ID",
                "I",
            )?
            .i()?;
        if embedded != absent {
            self.emitln(env, &format!("Embedded reference block ID {embedded}"))?;
        }
        let ids = object(env, &blocks, "getExternalContentIDs", "()Ljava/util/List;")?;
        self.coreBlocksDataSize = self.coreBlocksDataSize.wrapping_add(i64::from(int(
            env,
            &core,
            "getCompressedContentSize",
        )?));
        forEach(env, &ids, |env, key| {
            let id = int(env, key, "intValue")?;
            let ds = by_id.get(&id);
            let label = ds
                .map(|x| x.canonical.clone())
                .unwrap_or_else(|| id.to_string());
            let label = format!("External Block ({label}):");
            let block = env
                .call_method(
                    &blocks,
                    "getExternalBlock",
                    "(Ljava/lang/Integer;)Lhtsjdk/samtools/cram/structure/block/Block;",
                    &[key.into()],
                )?
                .l()?;
            let line = asString(env, &block)?;
            self.emitln(env, &format!("{label:<50} {line}"))?;
            self.updateDataDistribution(env, &block, id, ds)
        })?;
        self.recordCount =
            self.recordCount
                .wrapping_add(i64::from(int(env, slice, "getNumberOfRecords")?));
        Ok(())
    }
    fn updateDataDistribution(
        &mut self,
        env: &mut JNIEnv,
        block: &JObject,
        id: i32,
        ds: Option<&Series>,
    ) -> HtsResult<()> {
        let size = int(env, block, "getCompressedContentSize")?;
        match ds {
            Some(series) => merge(
                &mut self.externalDataSeriesDataSizes,
                series.label.clone(),
                size,
            ),
            None => merge(&mut self.externalTagDataSizes, id, size),
        }
        Ok(())
    }
    fn emitDataDistribution(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let formatter = env
            .call_static_method(
                "java/text/NumberFormat",
                "getIntegerInstance",
                "()Ljava/text/NumberFormat;",
                &[],
            )?
            .l()?;
        let grouped = |env: &mut JNIEnv, n: i64| -> HtsResult<String> {
            let formatted = env
                .call_method(&formatter, "format", "(J)Ljava/lang/String;", &[n.into()])?
                .l()?;
            asString(env, &formatted)
        };
        let total = grouped(env, self.coreBlocksDataSize)?;
        self.emitln(env, &format!("\nCore Block(s) Total: {total}\n"))?;
        self.emitln(env,"External Data Series Totals (external block resolution - all core data encodings accrue to the core block):\n")?;
        for (series, size) in &self.externalDataSeriesDataSizes {
            let value = grouped(env, *size)?;
            self.emitln(env, &format!("{series}: {value}"))?;
        }
        self.emitln(env, "\nTag Series Distribution:\n")?;
        for &(id, size) in &self.externalTagDataSizes {
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let tag = decomposeTagNameAndType(env, id)?;
                let value = grouped(env, size)?;
                self.emitln(env, &format!("{id} ({tag}): {value}"))
            })?;
        }
        Ok(())
    }
}
fn decomposeTagNameAndType(env: &mut JNIEnv, id: i32) -> HtsResult<String> {
    let name = env
        .call_static_method(
            "htsjdk/samtools/cram/structure/ReadTag",
            "intToNameType4Bytes",
            "(I)Ljava/lang/String;",
            &[id.into()],
        )?
        .l()?;
    asString(env, &name)
}
fn encodingDescriptorAsString(
    env: &mut JNIEnv,
    ty: &JObject,
    descriptor: &JObject,
    track: bool,
) -> HtsResult<(String, Option<i32>)> {
    let id = object(
        env,
        descriptor,
        "getEncodingID",
        "()Lhtsjdk/samtools/cram/structure/EncodingID;",
    )?;
    let ids = JObjectArray::from(
        env.call_static_method(
            ENCODING_ID,
            "values",
            "()[Lhtsjdk/samtools/cram/structure/EncodingID;",
            &[],
        )?
        .l()?,
    );
    let ordinal = int(env, &id, "getId")?;
    let name = env.get_object_array_element(&ids, ordinal)?;
    let name = asString(env, &name)?;
    let params = object(env, descriptor, "getEncodingParameters", "()[B")?;
    let encoding=env.call_static_method("htsjdk/samtools/cram/encoding/EncodingFactory","createCRAMEncoding","(Lhtsjdk/samtools/cram/structure/DataSeriesType;Lhtsjdk/samtools/cram/structure/EncodingID;[B)Lhtsjdk/samtools/cram/encoding/CRAMEncoding;",&[ty.into(),(&id).into(),(&params).into()])?.l()?;
    let external = if track {
        contentIDFromExternalDescriptor(env, &id, &encoding)?
    } else {
        None
    };
    let line = asString(env, &encoding)?;
    Ok((format!("{name} ({line})"), external))
}
fn contentIDFromExternalDescriptor(
    env: &mut JNIEnv,
    id: &JObject,
    encoding: &JObject,
) -> HtsResult<Option<i32>> {
    let kind = text(env, id, "name")?;
    if !matches!(kind.as_str(), "EXTERNAL" | "BYTE_ARRAY_STOP") {
        return Ok(None);
    }
    let params = object(env, encoding, "toSerializedEncodingParams", "()[B")?;
    let value = if kind == "EXTERNAL" {
        env.call_static_method(ITF8, "readUnsignedITF8", "([B)I", &[(&params).into()])?
            .i()?
    } else {
        let buffer = env
            .call_static_method(
                "java/nio/ByteBuffer",
                "wrap",
                "([B)Ljava/nio/ByteBuffer;",
                &[(&params).into()],
            )?
            .l()?;
        let little = env
            .get_static_field(
                "java/nio/ByteOrder",
                "LITTLE_ENDIAN",
                "Ljava/nio/ByteOrder;",
            )?
            .l()?;
        env.call_method(
            &buffer,
            "order",
            "(Ljava/nio/ByteOrder;)Ljava/nio/ByteBuffer;",
            &[(&little).into()],
        )?;
        env.call_method(&buffer, "get", "()B", &[])?;
        env.call_static_method(
            ITF8,
            "readUnsignedITF8",
            "(Ljava/nio/ByteBuffer;)I",
            &[(&buffer).into()],
        )?
        .i()?
    };
    Ok(Some(value))
}
