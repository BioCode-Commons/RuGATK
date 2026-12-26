//! Local BCI framing. Metadata and index integers are big endian. The IP
//! field on the terminal empty BGZF member is little endian.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, sv_features_header::SVFeaturesHeader};
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionary, SAMSequenceRecord, util::{BlockCompressedInputStream, BlockCompressedOutputStream},
};
use std::{fs::File, io::{self, Read, Seek, SeekFrom, Write}, path::Path};

fn user(message: impl ToString) -> Failure { Failure(2, message.to_string()) }

pub const FILE_POINTER_OFFSET: usize = 22;
const EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER: [u8; 40] = [
    31,139,8,4,0,0,0,0,0,255,18,0,66,67,2,0,39,0,73,80,8,0,
    0,0,0,0,0,0,0,0,3,0,0,0,0,0,0,0,0,0
];

fn invalid(msg: &str) -> io::Error { io::Error::new(io::ErrorKind::InvalidData, msg) }
fn isNewBlock(a: i64, b: i64) -> bool { (a ^ b) & !0xffff != 0 }

// DataOutputStream.writeUTF counts encoded bytes and writes the surrogate
// halves of supplementary characters separately, including modified NUL.
fn writeUTF(out: &mut impl Write, text: &str) -> io::Result<()> {
    let mut bytes = Vec::with_capacity(text.len());
    for c in text.encode_utf16() {
        match c {
            1..=127 => bytes.push(c as u8),
            0..=2047 => bytes.extend([0xc0 | (c >> 6) as u8, 0x80 | (c & 63) as u8]),
            _ => bytes.extend([0xe0 | (c >> 12) as u8, 0x80 | ((c >> 6) & 63) as u8, 0x80 | (c & 63) as u8]),
        }
    }
    let n = u16::try_from(bytes.len()).map_err(|_| invalid("encoded string too long"))?;
    out.write_all(&n.to_be_bytes())?;
    out.write_all(&bytes)
}
fn readUTF(input: &mut impl Read) -> io::Result<String> {
    let mut len = [0; 2];
    input.read_exact(&mut len)?;
    let mut bytes = vec![0; u16::from_be_bytes(len) as usize];
    input.read_exact(&mut bytes)?;
    let mut units = Vec::with_capacity(bytes.len());
    let mut it = bytes.into_iter();
    while let Some(c) = it.next() {
        let mut tail = || it.next().filter(|v| v & 0xc0 == 0x80)
            .map(|v| u16::from(v & 63)).ok_or_else(|| invalid("malformed input"));
        units.push(match c {
            0..=127 => u16::from(c),
            192..=223 => (u16::from(c & 31) << 6) | tail()?,
            224..=239 => (u16::from(c & 15) << 12) | (tail()? << 6) | tail()?,
            _ => return Err(invalid("malformed input")),
        });
    }
    String::from_utf16(&units).map_err(|_| invalid("unpaired surrogate"))
}
pub(crate) fn readInt(input: &mut impl Read) -> io::Result<i32> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes)?;
    Ok(i32::from_be_bytes(bytes))
}
struct IndexEntry { contig: i32, start: i32, end: i32, position: i64 }

pub struct Writer {
    out: BlockCompressedOutputStream<'static>,
    os: File,
    header: SVFeaturesHeader,
    entries: Vec<IndexEntry>,
    pending: Option<IndexEntry>,
    path: String,
}
impl Writer {
    pub fn new(path: &Path, header: SVFeaturesHeader, level: i32) -> HtsResult<Self> {
        let os = File::create(path).map_err(user)?;
        let out = BlockCompressedOutputStream::withCompressionLevel(os.try_clone().map_err(user)?, None, level).map_err(user)?;
        let mut w = Self { out, os, header, entries: Vec::new(), pending: None, path: path.display().to_string() };
        if w.header.getSampleNames().is_empty() {
            return Err(user(format!("Attempting to create {} with an empty list of sample names.  It won't go well.", w.path)));
        }
        w.writeHeader().map_err(|_| user(format!("can't write header to {}", w.path)))?;
        Ok(w)
    }
    fn writeHeader(&mut self) -> io::Result<()> {
        writeUTF(&mut self.out, self.header.getClassName())?;
        writeUTF(&mut self.out, self.header.getVersion())?;
        let names = self.header.getSampleNames();
        self.out.write_all(&(names.len() as i32).to_be_bytes())?;
        for name in names { writeUTF(&mut self.out, name)?; }
        let dict = self.header.getDictionary().ok_or_else(|| invalid("null dictionary"))?;
        self.out.write_all(&dict.size().to_be_bytes())?;
        for rec in dict.getSequences() {
            self.out.write_all(&rec.getSequenceLength().to_be_bytes())?;
            writeUTF(&mut self.out, rec.getSequenceName().ok_or_else(|| invalid("null name"))?)?;
        }
        self.out.flush()
    }
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getSampleIndex(&self, sample: &str) -> HtsResult<i32> {
        self.header.getSampleIndex(sample).map(|idx| idx as i32)
            .ok_or_else(|| user(format!("Can't find index for sampleName {sample}.  Supply a complete list of sample names.")))
    }
    pub fn getContigIndex(&self, contig: &str) -> HtsResult<i32> {
        self.header.getDictionary().map(|d| d.getSequenceIndex(contig)).filter(|i| *i >= 0)
            .ok_or_else(|| user(format!("can't find contig name {contig}.  Please check your dictionaries for completeness and consistency.")))
    }
    pub fn write(&mut self, contig: i32, start: i32, end: i32,
        encode: impl FnOnce(&mut BlockCompressedOutputStream<'static>) -> io::Result<()>) -> HtsResult<()> {
        let position = self.out.getPosition();
        encode(&mut self.out).map_err(|_| user(format!("can't write to {}", self.path)))?;
        // Match the two early returns in the Java writer. A first object
        // starts the entry even when that object itself spans a block.
        if let Some(last) = self.pending.as_mut() {
            if last.contig == contig {
                last.end = last.end.max(end);
                if isNewBlock(position, self.out.getPosition()) { self.addIndexEntry(); }
                return Ok(());
            }
            self.addIndexEntry();
        }
        self.pending = Some(IndexEntry { contig, start, end, position });
        Ok(())
    }
    fn addIndexEntry(&mut self) {
        if let Some(entry) = self.pending.take() { self.entries.push(entry); }
    }
    pub fn close(mut self) -> HtsResult<()> {
        self.addIndexEntry();
        self.out.flush().map_err(user)?;
        let index = self.out.getPosition();
        self.out.write(&(self.entries.len() as i32).to_be_bytes()).map_err(user)?;
        for entry in self.entries {
            for n in [entry.contig, entry.start, entry.end] {
                self.out.write(&n.to_be_bytes()).map_err(user)?;
            }
            self.out.write(&entry.position.to_be_bytes()).map_err(user)?;
        }
        self.out.closeWithTerminator(false).map_err(user)?;
        let mut block = EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER;
        block[FILE_POINTER_OFFSET..FILE_POINTER_OFFSET + 8].copy_from_slice(&index.to_le_bytes());
        self.os.write_all(&block).map_err(user)
    }
}

pub struct Reader {
    pub header: SVFeaturesHeader,
    pub stream: BlockCompressedInputStream<'static>,
    indexFilePointer: i64,
    #[cfg(feature = "jvm-free")]
    index: Option<Vec<IndexEntry>>,
    #[cfg(feature = "jvm-free")]
    path: String,
}
impl Reader {
    pub fn new(path: &Path) -> HtsResult<Self> {
        let indexFilePointer = Self::findIndexFilePointer(path)?;
        let mut stream = BlockCompressedInputStream::fromFile(path).map_err(user)?;
        let header = Self::readHeader(&mut stream)
            .map_err(|_| user(format!("can't read header from {}", path.display())))?;
        Ok(Self { header, stream, indexFilePointer,
            #[cfg(feature = "jvm-free")]
            index: None,
            #[cfg(feature = "jvm-free")]
            path: path.display().to_string(),
        })
    }
    fn findIndexFilePointer(path: &Path) -> HtsResult<i64> {
        let mut ss = File::open(path).map_err(|_| user(format!("unable to open {}", path.display())))?;
        let mut block = [0; 40];
        let fail = || Failure(2, format!("unable to recover index pointer from final block of {}", path.display()));
        ss.seek(SeekFrom::End(-40)).and_then(|_| ss.read_exact(&mut block)).map_err(|_| user(format!("unable to read final bgzip block from {}", path.display())))?;
        let mut pointer = [0; 8];
        pointer.copy_from_slice(&block[FILE_POINTER_OFFSET..FILE_POINTER_OFFSET+8]);
        block[FILE_POINTER_OFFSET..FILE_POINTER_OFFSET+8].fill(0);
        if block != EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER { return Err(fail()); }
        Ok(i64::from_le_bytes(pointer))
    }
    fn readHeader(input: &mut impl Read) -> io::Result<SVFeaturesHeader> {
        let class = readUTF(input)?;
        let version = readUTF(input)?;
        let mut samples = Vec::new();
        for _ in 0..readInt(input)? { samples.push(readUTF(input)?); }
        let mut dict = SAMSequenceDictionary::new();
        for _ in 0..readInt(input)? {
            let length = readInt(input)?;
            let name = readUTF(input)?;
            dict.addSequence(SAMSequenceRecord::new(&name, length).map_err(|e| invalid(&e.to_string()))?)
                .map_err(|e| invalid(&e))?;
        }
        Ok(SVFeaturesHeader::new(&class, &version, Some(dict), samples))
    }
    pub fn hasNext(&self) -> bool {
        let position = self.stream.getPosition();
        position > 0 && position < self.indexFilePointer
    }
    #[cfg(feature = "jvm-free")]
    fn loadIndex(&mut self) -> io::Result<()> {
        let data = self.stream.getPosition();
        self.stream.seek(self.indexFilePointer)?;
        let mut entries = Vec::new();
        for _ in 0..readInt(&mut self.stream)? {
            let contig = readInt(&mut self.stream)?;
            let start = readInt(&mut self.stream)?;
            let end = readInt(&mut self.stream)?;
            let mut pos = [0; 8];
            self.stream.read_exact(&mut pos)?;
            entries.push(IndexEntry { contig, start, end, position: i64::from_be_bytes(pos) });
        }
        self.stream.seek(data)?;
        self.index = Some(entries);
        Ok(())
    }

    #[cfg(feature = "jvm-free")]
    pub fn query(&mut self, chr: &str, start: i32, end: i32,
        apply: impl FnMut(crate::depth_evidence::DepthEvidence) -> HtsResult<()>) -> HtsResult<()> {
        self.queryTyped(chr, start, end, crate::depth_evidence_bci_codec::decode, apply)
    }
    #[cfg(feature = "jvm-free")]
    pub(crate) fn queryTyped<F: ruhtsjdk::htsjdk::tribble::Feature>(
        &mut self, chr: &str, start: i32, end: i32,
        decode: fn(&mut Self) -> HtsResult<F>, mut apply: impl FnMut(F) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.index.is_none() {
            self.loadIndex().map_err(|_| user(format!("unable to read index from {}", self.path)))?;
        }
        let id = self.header.getDictionary().map_or(-1, |d| d.getSequenceIndex(chr));
        // SVIntervalTree first selects blocks using half-open intervals.
        // Inside a selected block OverlapIterator compares inclusive ends.
        let entries = self.index.as_deref().unwrap_or_default();
        let begin = entries.partition_point(|e| e.contig < id);
        let limit = entries.partition_point(|e| e.contig <= id && (e.contig != id || e.start < end));
        for i in begin..limit {
            let entry = &self.index.as_ref().expect("loaded index")[i];
            if entry.end <= start { continue; }
            let pos = entry.position;
            self.stream.seek(pos).map_err(|_| user(format!("unable to position stream for {}", self.path)))?;
            while self.hasNext() && !isNewBlock(pos, self.stream.getPosition()) {
                let feature = decode(self)?;
                if feature.getContig() != Some(chr) || feature.getStart() > end { return Ok(()); }
                if feature.getEnd() >= start { apply(feature)?; }
            }
        }
        Ok(())
    }
}

// Existing remote URI handling is retained for the transitional JVM entry.
// Local files share the same Rust reader and header checks in either build.
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn readFeatureHeader(env: &mut jni::JNIEnv, raw: &str, expected: &str) -> HtsResult<()> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    let Ok(file) = HtsPath::new(raw) else { return remote::readFeatureHeader(env, raw, expected) };
    let Ok(path) = file.toPath() else { return remote::readFeatureHeader(env, raw, expected) };
    let mut r = Reader::new(path).map_err(|e| Failure(e.0, e.1.replace(&path.display().to_string(), raw)))?;
    let name = r.header.getClassName();
    if name != expected {
        return Err(user(format!("can't use {raw} to read {expected} features -- it contains {name} features")));
    }
    r.stream.close().map_err(|_| user(format!("unable to close {raw}")))
}

#[cfg(feature = "htsjdk-jni")]
mod remote {
use crate::reference_types::{exception_if, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};

const FILE_POINTER_OFFSET: usize = 22;
// BGZF's 28-byte empty terminator plus the GATK 12-byte "IP" subfield.
const EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER: [u8; 40] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 18, 0, 66, 67, 2, 0, 39, 0, 73, 80, 8, 0, 1, 2, 3, 4, 5, 6,
    7, 8, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
fn ioError<T>(env: &mut JNIEnv, result: HtsResult<T>, message: String) -> HtsResult<T> {
    match result {
        Err(_) if exception_if(env, "java/io/IOException")?.is_some() => Err(Failure(2, message)),
        other => other,
    }
}
fn findIndexFilePointer(env: &mut JNIEnv, ss: &JObject, path: &str) -> HtsResult<i64> {
    let block = (|| -> HtsResult<Vec<u8>> {
        let end = env.call_method(ss, "length", "()J", &[])?.j()?;
        env.call_method(ss, "seek", "(J)V", &[(end - 40).into()])?;
        let block = env.new_byte_array(40)?;
        env.call_method(ss, "readFully", "([B)V", &[(&block).into()])?;
        env.call_method(ss, "seek", "(J)V", &[0_i64.into()])?;
        Ok(env.convert_byte_array(block)?)
    })();
    let block = ioError(
        env,
        block,
        format!("unable to read final bgzip block from {path}"),
    )?;
    let ptr = FILE_POINTER_OFFSET..FILE_POINTER_OFFSET + 8;
    if block[..ptr.start] != EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER[..ptr.start]
        || block[ptr.end..] != EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER[ptr.end..]
    {
        return Err(Failure(
            2,
            format!("unable to recover index pointer from final block of {path}"),
        ));
    }
    Ok(i64::from_le_bytes(
        block[ptr].try_into().expect("index pointer is eight bytes"),
    ))
}
fn readHeader(env: &mut JNIEnv, dis: &JObject) -> HtsResult<String> {
    let name = text(env, dis, "readUTF")?;
    let _version = text(env, dis, "readUTF")?;
    let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
    // The original validates the initial capacity even for a malformed negative count.
    let samples = env.new_object("java/util/ArrayList", "(I)V", &[n.into()])?;
    for _ in 0..n {
        env.with_local_frame(4, |env| -> HtsResult<()> {
            let s = env
                .call_method(dis, "readUTF", "()Ljava/lang/String;", &[])?
                .l()?;
            env.call_method(&samples, "add", "(Ljava/lang/Object;)Z", &[(&s).into()])?;
            Ok(())
        })?;
    }
    let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
    let sequences = env.new_object("java/util/ArrayList", "(I)V", &[n.into()])?;
    for _ in 0..n {
        env.with_local_frame(5, |env| -> HtsResult<()> {
            let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
            let s = env
                .call_method(dis, "readUTF", "()Ljava/lang/String;", &[])?
                .l()?;
            let record = env.new_object(
                "htsjdk/samtools/SAMSequenceRecord",
                "(Ljava/lang/String;I)V",
                &[(&s).into(), n.into()],
            )?;
            env.call_method(
                &sequences,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&record).into()],
            )?;
            Ok(())
        })?;
    }
    env.new_object(
        "htsjdk/samtools/SAMSequenceDictionary",
        "(Ljava/util/List;)V",
        &[(&sequences).into()],
    )?;
    Ok(name)
}
pub(super) fn readFeatureHeader(env: &mut JNIEnv, path: &str, expected: &str) -> HtsResult<()> {
    let raw = env.new_string(path)?;
    let factory = env
        .call_static_method(
            "htsjdk/samtools/seekablestream/SeekableStreamFactory",
            "getInstance",
            "()Lhtsjdk/samtools/seekablestream/ISeekableStreamFactory;",
            &[],
        )?
        .l()?;
    let opened = env
        .call_method(
            factory,
            "getStreamFor",
            "(Ljava/lang/String;)Lhtsjdk/samtools/seekablestream/SeekableStream;",
            &[(&raw).into()],
        )
        .and_then(|v| v.l())
        .map_err(Into::into);
    let ss = ioError(env, opened, format!("unable to open {path}"))?;
    findIndexFilePointer(env, &ss, path)?;
    let stream = env.new_object(
        "htsjdk/samtools/seekablestream/SeekableBufferedStream",
        "(Lhtsjdk/samtools/seekablestream/SeekableStream;)V",
        &[(&ss).into()],
    )?;
    let block = env.new_object(
        "htsjdk/samtools/util/BlockCompressedInputStream",
        "(Lhtsjdk/samtools/seekablestream/SeekableStream;)V",
        &[(&stream).into()],
    )?;
    let dis = env.new_object(
        "java/io/DataInputStream",
        "(Ljava/io/InputStream;)V",
        &[(&block).into()],
    )?;
    let header = readHeader(env, &dis);
    let name = ioError(env, header, format!("can't read header from {path}"))?;
    env.call_method(&block, "getPosition", "()J", &[])?;
    if name != expected {
        return Err(Failure(
            2,
            format!("can't use {path} to read {expected} features -- it contains {name} features"),
        ));
    }
    let closed = env
        .call_method(dis, "close", "()V", &[])
        .map(|_| ())
        .map_err(Into::into);
    ioError(env, closed, format!("unable to close {path}"))
}
}
