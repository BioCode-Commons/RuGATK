//! Per-partition and per-library statistics consumed by SV discovery.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{createFile, GATKSparkTool},
    spark_int_histogram::IntHistogram,
    sv_library_statistics::LibraryStatistics,
    sv_read_filter::SVReadFilter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag};
use rupicard_jdk::java::lang::{double::floatToString, j_str::JStr};
use std::{
    collections::HashSet,
    io::{BufWriter, Write},
    sync::Arc,
};

const MIN_COVERAGE: f32 = 10.0;
pub(crate) const CDF_PREFIX: &str = "template size cumulative counts:";

struct LibraryRawStatistics {
    fragmentSizes: IntHistogram,
    nReads: i64,
    nBases: i64,
    totalBaseQuality: i64,
}
impl LibraryRawStatistics {
    fn new(maxTrackedFragmentLength: usize) -> Self {
        Self {
            fragmentSizes: IntHistogram::new(maxTrackedFragmentLength),
            nReads: 0,
            nBases: 0,
            totalBaseQuality: 0,
        }
    }
    fn addRead(
        &mut self,
        readLength: i32,
        summedQuals: i32,
        templateLength: i32,
        testable: bool,
    ) -> HtsResult<()> {
        self.nReads += 1;
        self.nBases += i64::from(readLength);
        self.totalBaseQuality += i64::from(summedQuals);
        if testable {
            self.fragmentSizes
                .addObservation(templateLength.wrapping_abs())?;
        }
        Ok(())
    }
    fn createLibraryStatistics(self, nRefBases: i64) -> LibraryStatistics {
        LibraryStatistics::new(
            self.fragmentSizes.getCDF(),
            self.nBases,
            self.nReads,
            self.totalBaseQuality,
            nRefBases,
        )
    }
}

#[derive(Default)]
struct PartitionStatistics {
    nReads: i64,
    first: Option<(i32, i32)>,
    last: Option<(i32, i32)>,
    span: i32,
}
impl PartitionStatistics {
    fn add(
        &mut self,
        libraries: &mut Vec<(Option<String>, LibraryRawStatistics)>,
        read: &SAMRecord,
        header: &SAMFileHeader,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
    ) -> HtsResult<Option<i32>> {
        if !SVReadFilter::isMappedPrimary(read) {
            return Ok(None);
        }
        let group = read.getStringAttribute(SAMTag::RG).map_err(user)?;
        let library = header.getReadGroup(group).and_then(|rg| rg.getLibrary());
        let index = match libraries
            .iter()
            .position(|(name, _)| name.as_deref() == library)
        {
            Some(index) => index,
            None => {
                libraries.push((
                    library.map(str::to_owned),
                    LibraryRawStatistics::new(maxTrackedFragmentLength),
                ));
                libraries.len() - 1
            }
        };
        let aligned = crate::cigar_utils::countAlignedBases(read.getCigar().map_err(user)?);
        let testable = filter.isTemplateLenTestable(read, aligned)?;
        let qualities = read
            .getBaseQualities()
            .unwrap_or_default()
            .iter()
            .fold(0i32, |n, &q| n.wrapping_add(i32::from(q as i8)));
        self.nReads += 1;
        libraries[index]
            .1
            .addRead(aligned, qualities, read.getInferredInsertSize(), testable)?;
        let contig = header.getSequenceIndex(read.getReferenceName());
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(user)?.wrapping_add(1);
        self.first.get_or_insert((contig, start));
        let previous = self
            .last
            .filter(|&(id, _)| id == contig)
            .map_or(start, |(_, last)| last);
        self.span = self.span.wrapping_add(end.wrapping_sub(previous));
        self.last = Some((contig, end));
        Ok(Some(aligned))
    }
}

pub struct ReadMetadata {
    pub(crate) header: Arc<SAMFileHeader>,
    pub(crate) crossContigsToIgnore: HashSet<i32>,
    pub(crate) avgReadLen: i32,
    partitions: Vec<PartitionStatistics>,
    maxReadsInPartition: i64,
    nReads: i64,
    pub(crate) coverage: f32,
    meanBaseQuality: f32,
    pub(crate) libraries: Vec<(Option<String>, LibraryStatistics)>,
}

fn bucket(name: Option<&str>, capacity: usize) -> usize {
    let code = name.map_or(0, |s| JStr::from(s).hashCode() as u32);
    ((code ^ (code >> 16)) as usize) & (capacity - 1)
}

impl ReadMetadata {
    pub(crate) fn new(
        ctx: GATKSparkTool,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
        layout: (u64, usize),
    ) -> HtsResult<Self> {
        Self::collect(
            layout,
            ctx,
            filter,
            maxTrackedFragmentLength,
            HashSet::new(),
            |_, _, _| Ok(()),
        )
    }
    pub(crate) fn withReads(
        layout: (u64, usize),
        ctx: GATKSparkTool,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
        crossContigsToIgnore: HashSet<i32>,
        retain: impl FnMut(usize, SAMRecord, Option<i32>) -> HtsResult<()>,
    ) -> HtsResult<Self> {
        Self::collect(
            layout,
            ctx,
            filter,
            maxTrackedFragmentLength,
            crossContigsToIgnore,
            retain,
        )
    }

    fn collect(
        (split, count): (u64, usize),
        ctx: GATKSparkTool,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
        crossContigsToIgnore: HashSet<i32>,
        mut retain: impl FnMut(usize, SAMRecord, Option<i32>) -> HtsResult<()>,
    ) -> HtsResult<Self> {
        let mut reads = ctx.reads.ok_or("Missing reads")?;
        if count > 1 {
            reads.includeFileSource()?;
        }
        let header = reads.sharedHeader();
        let mut partitions = Vec::new();
        partitions
            .try_reserve_exact(count)
            .map_err(|_| Failure(3, "Too many BAM input partitions".into()))?;
        partitions.resize_with(count, PartitionStatistics::default);
        // LibraryRawStatistics sums integer counts and bins. Accumulating them
        // directly avoids a separate 10,002-bin histogram per library per split.
        let mut combinedMaps = Vec::new();
        let mut grouped = reads.fixPartitionsIfQueryGrouped();
        reads.forEachOwnedRead(vec![], ctx.intervals.as_deref(), ctx.unmapped, |read| {
            let id = crate::reads_spark_source::ReadsSparkSource::bamPartitionIndex(
                &read, split, count,
            )?;
            // Spark moves the leading group before filtering unmapped or
            // secondary reads, even if the preceding partition ended in a
            // different name.
            let id = match grouped.as_mut() {
                None => id,
                Some(groups) => {
                    groups.putReadsWithTheSameNameInTheSamePartition(id, read.getReadName())
                }
            };
            let aligned = partitions[id].add(
                &mut combinedMaps,
                &read,
                &header,
                filter,
                maxTrackedFragmentLength,
            )?;
            retain(id, read, aligned)
        })?;
        let nReads = partitions.iter().map(|p| p.nReads).sum::<i64>();
        let maxReadsInPartition = partitions.iter().map(|p| p.nReads).max().unwrap_or(0);
        if nReads == 0 {
            return Err(Failure(
                3,
                "java.lang.ArithmeticException: / by zero".into(),
            ));
        }
        let nReadBases = combinedMaps.iter().map(|(_, s)| s.nBases).sum::<i64>();
        let nRefBases = header.getSequenceDictionary().getReferenceLength();
        let totalBaseQuals = combinedMaps
            .iter()
            .map(|(_, s)| s.totalBaseQuality)
            .sum::<i64>();
        let coverage = (nReadBases as f32 / nRefBases as f32).max(MIN_COVERAGE);
        let meanBaseQuality = totalBaseQuals as f32 / nReadBases as f32;
        // Preserve HashMap encounter order through the default map used
        // for accumulation and the explicitly sized final statistics map.
        let n = combinedMaps.len();
        let capacity = (n * 4 / 3 + 1).next_power_of_two();
        let defaultCapacity = (n * 4).div_ceil(3).next_power_of_two().max(16);
        combinedMaps.sort_by_key(|(name, _)| bucket(name.as_deref(), defaultCapacity));
        combinedMaps.sort_by_key(|(name, _)| bucket(name.as_deref(), capacity));
        let libraries = combinedMaps
            .into_iter()
            .map(|(key, stats)| (key, stats.createLibraryStatistics(nRefBases)))
            .collect();
        Ok(Self {
            header,
            crossContigsToIgnore,
            avgReadLen: (nReadBases / nReads) as i32,
            partitions,
            maxReadsInPartition,
            nReads,
            coverage,
            meanBaseQuality,
            libraries,
        })
    }
    pub(crate) fn getMedianPartitionSpan(&self) -> i32 {
        let mut spans: Vec<_> = self.partitions.iter().map(|p| p.span).collect();
        let mid = spans.len() / 2;
        *spans.select_nth_unstable(mid).1
    }
    pub(crate) fn getAccurateKmerCoverage(&self, k: i32) -> f32 {
        let error = 10.0_f64.powf(self.meanBaseQuality as f64 / -10.0);
        self.coverage * ((k as f64 * (-error).ln_1p()).exp() as f32)
    }
    pub(crate) fn getMaxMedianFragmentSize(&self) -> i32 {
        self.libraries.iter().map(|(_, stats)| stats.median).max().unwrap_or(0)
    }
    pub(crate) fn getAllPartitionBounds(&self) -> Vec<crate::partition_crossing_checker::PartitionBounds> {
        use crate::partition_crossing_checker::PartitionBounds;
        self.partitions.iter().map(|part| {
            let (firstContigID, firstStart) = part.first.unwrap_or((PartitionBounds::UNMAPPED, -1));
            let (lastContigID, lastEnd) = part.last.unwrap_or((PartitionBounds::UNMAPPED, -1));
            PartitionBounds {firstContigID, firstStart, lastContigID, lastEnd}
        }).collect()
    }
    pub(crate) fn getContigID(&self, name: &str) -> HtsResult<i32> {
        Self::contigID(&self.header, name)
    }
    pub(crate) fn contigID(header: &SAMFileHeader, name: &str) -> HtsResult<i32> {
        let id = header.getSequenceIndex(name);
        if id < 0 {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such contig name: {name}")));
        }
        Ok(id)
    }
    pub(crate) fn getLibraryIndex(&self, read: &SAMRecord) -> HtsResult<usize> {
        let name=match read.getStringAttribute(SAMTag::RG).map_err(user)? {
            None=>None,
            Some(group)=>self.header.getReadGroup(group).ok_or_else(||Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such read group in header: {group}")))?.getLibrary()
        };
        self.libraries.iter().position(|(n,_)|n.as_deref()==name).ok_or_else(||Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such library: {}",name.unwrap_or("null"))))
    }
    pub(crate) fn writeMetadata(&self, path: &str) -> HtsResult<()> {
        let mut output = BufWriter::new(createFile(path)?);
        self.render(&mut output).and_then(|_|output.flush()).map_err(|_|Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Can't write metadata file.".into()))
    }
    fn render(&self, out: &mut impl Write) -> std::io::Result<()> {
        writeln!(out, "#reads:\t{}", self.nReads)?;
        writeln!(out, "#partitions:\t{}", self.partitions.len())?;
        writeln!(out, "max reads/partition:\t{}", self.maxReadsInPartition)?;
        writeln!(out, "coverage:\t{}", floatToString(self.coverage))?;
        writeln!(out, "meanQ:\t{}", floatToString(self.meanBaseQuality))?;
        writeln!(out, "\nLibrary Statistics")?;
        for (name, s) in &self.libraries {
            writeln!(
                out,
                "{}:\t{}-{}+{}\t{}\t{}\t{}\t{}",
                name.as_deref().unwrap_or("NoGroup"),
                s.median,
                floatToString(s.negativeMAD),
                floatToString(s.positiveMAD),
                floatToString(s.coverage),
                floatToString(s.meanBaseQuality),
                s.nReads,
                floatToString(s.readStartFrequency)
            )?;
            write!(out, "{CDF_PREFIX}")?;
            for &fraction in &s.fragmentSizeCDF.cdfFractions {
                // The JVM chooses Math.round(float), including NaN -> 0.
                let count = (fraction * s.fragmentSizeCDF.nCounts as f32).round() as i32;
                write!(out, "\t{count}")?;
            }
            writeln!(out)?;
        }
        writeln!(out, "\nPartition Boundaries")?;
        for (i, p) in self.partitions.iter().enumerate() {
            let (a, b) = p.first.unwrap_or((i32::MAX, -1));
            let (c, d) = p.last.unwrap_or((i32::MAX, -1));
            writeln!(out, "{i}\t{a}\t{b}\t{c}\t{d}")?;
        }
        writeln!(out, "contigs map:")?;
        for (i, record) in self
            .header
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .enumerate()
        {
            writeln!(out, "{i}:{}", record.getSequenceName().unwrap_or("null"))?;
        }
        Ok(())
    }
}

// The output primitive widths and string framing follow the Kryo Output
// bundled in GATK 4.7.0.0. A primitive crossing a boundary moves in its
// entirety to the next buffer. The byte stream is big-endian.
pub(crate) struct KryoOutput<W> {
    stream: W,
    bytes: [u8; 4096],
    used: usize,
}
impl KryoOutput<Vec<u8>> {
    /// Reuse the same encoding as the metadata writer. Normally both names
    /// fit the fixed buffer and no additional allocation or copy is needed.
    pub(crate) fn writeReferenceNames(
        &mut self, output: &mut impl Write, referenceName: &str, mateReferenceName: &str,
    ) -> std::io::Result<()> {
        self.stream.clear();
        self.used = 0;
        self.writeString(Some(referenceName))?;
        self.writeString(Some(mateReferenceName))?;
        if !self.stream.is_empty() {
            output.write_all(&self.stream)?;
        }
        output.write_all(&self.bytes[..self.used])
    }
}
impl<W: Write> KryoOutput<W> {
    pub(crate) fn new(stream: W) -> Self {
        Self {
            stream,
            bytes: [0; 4096],
            used: 0,
        }
    }
    pub(crate) fn flush(&mut self) -> std::io::Result<()> {
        self.stream.write_all(&self.bytes[..self.used])?;
        self.used = 0;
        Ok(())
    }
    #[inline]
    fn fixed(&mut self, data: &[u8]) -> std::io::Result<()> {
        if self.bytes.len() - self.used < data.len() {
            self.flush()?;
        }
        self.bytes[self.used..self.used + data.len()].copy_from_slice(data);
        self.used += data.len();
        Ok(())
    }
    pub(crate) fn writeInt(&mut self, value: i32) -> std::io::Result<()> {
        self.fixed(&value.to_be_bytes())
    }
    pub(crate) fn writeBytes(&mut self, data: &[u8]) -> std::io::Result<()> {
        if data.len() >= self.bytes.len() {
            self.flush()?;
            self.stream.write_all(data)
        } else {
            self.fixed(data)
        }
    }
    fn writeLong(&mut self, value: i64) -> std::io::Result<()> {
        self.fixed(&value.to_be_bytes())
    }
    fn writeFloat(&mut self, value: f32) -> std::io::Result<()> {
        // java.lang.Float.floatToIntBits canonicalizes NaN.
        let bits = if value.is_nan() {
            0x7fc0_0000
        } else {
            value.to_bits()
        };
        self.fixed(&bits.to_be_bytes())
    }
    fn writeUtf8Length(&mut self, length: usize) -> std::io::Result<()> {
        let mut prefix = [0u8; 5];
        let mut rest = length >> 6;
        prefix[0] = 0x80 | (length as u8 & 0x3f) | if rest > 0 { 0x40 } else { 0 };
        let mut n = 1;
        while rest != 0 {
            let part = rest as u8 & 0x7f;
            rest >>= 7;
            prefix[n] = part | if rest > 0 { 0x80 } else { 0 };
            n += 1;
        }
        self.fixed(&prefix[..n])
    }
    pub(crate) fn writeString(&mut self, text: Option<&str>) -> std::io::Result<()> {
        let Some(s) = text else {
            return self.fixed(&[0x80]);
        };
        if (2..64).contains(&s.len()) && s.is_ascii() {
            let (last, rest) = s.as_bytes().split_last().unwrap();
            let first = rest.len().min(self.bytes.len() - self.used);
            self.fixed(&rest[..first])?;
            self.fixed(&rest[first..])?;
            return self.fixed(&[last | 0x80]);
        }
        let count = s.encode_utf16().count();
        if count >= i32::MAX as usize {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "String exceeds Java length limit",
            ));
        }
        self.writeUtf8Length(count + 1)?;
        for c in s.encode_utf16() {
            // Kryo encodes surrogate pairs as two independent UTF-16 units.
            if c < 0x80 {
                self.fixed(&[c as u8])?;
            } else if c < 0x800 {
                self.fixed(&[0xc0 | (c >> 6) as u8])?;
                self.fixed(&[0x80 | (c & 63) as u8])?;
            } else {
                self.fixed(&[0xe0 | (c >> 12) as u8])?;
                self.fixed(&[0x80 | ((c >> 6) & 63) as u8, 0x80 | (c & 63) as u8])?;
            }
        }
        Ok(())
    }
}

impl ReadMetadata {
    /// Local branch of BucketUtils.openFile. FileInputStream normalizes
    /// repeated and trailing separators but leaves "." and ".." intact.
    pub(crate) fn openMetadataInput(raw: &str) -> HtsResult<Box<dyn std::io::Read>> {
        use ruhtsjdk::htsjdk::samtools::util::IOUtil;
        use rupicard_jdk::java::io::file::file_name;
        use std::io::{Error, ErrorKind, Read};
        if raw.starts_with("gs://") || raw.starts_with("hdfs://") {
            return Err(Failure(69, "A local read metadata file is required.".into()));
        }
        let path = file_name(raw);
        let failure = |message: String| Failure(2, format!(
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile: Couldn't read file. Error was: {raw} with exception: {message}"
        ));
        let cause = |error: &Error| {
            let message = error.to_string();
            let reason = message.split(" (os error ").next().unwrap_or(&message);
            failure(format!("{path} ({reason})"))
        };
        if IOUtil::hasBlockCompressedExtension(raw) {
            return IOUtil::openGzipFileForReading(&path).map_err(|error| {
                if let Some(e) = error.getCause() {
                    if e.raw_os_error().is_some() || e.kind() == ErrorKind::IsADirectory {
                        return cause(e);
                    }
                }
                let mut signature = [0; 2];
                if std::fs::File::open(&path)
                    .and_then(|mut f| f.read_exact(&mut signature)).is_ok()
                    && signature != [0x1f, 0x8b]
                {
                    return failure("Not in GZIP format".into());
                }
                failure(error.getMessage().into())
            });
        }
        let file = std::fs::File::open(&path).map_err(|e| cause(&e))?;
        if file.metadata().is_ok_and(|m| m.is_dir()) {
            return Err(failure(format!("{path} (Is a directory)")));
        }
        Ok(Box::new(file))
    }

    /// ReadMetadata.Serializer.readStandalone, projected onto the library
    /// CDFs needed for insert sizes. Consume each field in serializer order.
    /// CalcMetadataSpark's untagged output is a different format.
    pub(crate) fn readStandaloneCDFs(path: &str) -> HtsResult<Vec<crate::spark_int_histogram::CDF>> {
        use crate::{sam_record_serializer::readString, spark_int_histogram::CDF};
        use rupicard_jdk::java::util::hash_map::HashMap;
        use std::io::{BufReader, Read};
        fn invalid() -> Failure {
            Failure(2, "Invalid read-metadata serialization".into())
        }
        fn fixed<const N: usize>(stream: &mut impl Read) -> HtsResult<[u8; N]> {
            let mut v = [0; N];
            stream.read_exact(&mut v).map_err(|_| invalid())?;
            Ok(v)
        }
        fn count(stream: &mut impl Read) -> HtsResult<usize> {
            usize::try_from(i32::from_be_bytes(fixed(stream)?)).map_err(|_| invalid())
        }
        let mut input = BufReader::new(Self::openMetadataInput(path)?);
        // The on-disk Kryo magic is an ASCII string with a terminating
        // high bit. Restrict the first read in case this is a text input.
        const MAGIC_STRING: &str = "9wdgy2yEbw0jg";
        const VERSION_STRING: &str = "0.1";
        if readString(&mut input.by_ref().take(MAGIC_STRING.len() as u64))?.as_deref() != Some(MAGIC_STRING)
            || readString(&mut input)?.as_deref() != Some(VERSION_STRING)
        {
            return Err(invalid());
        }
        for _ in 0..count(&mut input)? {
            fixed::<4>(&mut input)?;
        }
        for _ in 0..count(&mut input)? {
            readString(&mut input)?;
            readString(&mut input)?;
        }
        let contigs = count(&mut input)?;
        for _ in 0..contigs {
            readString(&mut input)?;
            if count(&mut input)? >= contigs {
                return Err(invalid());
            }
        }
        // nReads, avgReadLen, nRefBases, maxReadsInPartition, coverage, meanBaseQuality
        fixed::<36>(&mut input)?;
        for _ in 0..count(&mut input)? {
            fixed::<20>(&mut input)?; // PartitionBounds: five ints
        }
        let mut libraries = Vec::new();
        for _ in 0..count(&mut input)? {
            let key = readString(&mut input)?;
            let mut cdfFractions = Vec::new();
            for _ in 0..count(&mut input)? {
                cdfFractions.push(f32::from_be_bytes(fixed(&mut input)?));
            }
            let nCounts = i64::from_be_bytes(fixed(&mut input)?);
            fixed::<20>(&mut input)?; // two floats, a long and a float
            libraries.push((key, CDF { cdfFractions, nCounts }));
        }
        // Java traverses the deserialized HashMap, including the last
        // value for each duplicate library. Keep that order for f64 sums.
        let mut order = HashMap::withCapacity((libraries.len() * 4 / 3 + 1) as i32)
            .map_err(|_| invalid())?;
        let unsupported = |_| Failure(69, "Metadata requires Java tree bin ordering".into());
        for (i, (key, _)) in libraries.iter().enumerate() {
            order.put(key.as_deref(), i).map_err(unsupported)?;
        }
        let indices: Vec<_> = order.entrySet().map_err(unsupported)?.map(|(_, &i)| i).collect();
        let mut cdfs: Vec<_> = libraries.into_iter().map(|(_, cdf)| Some(cdf)).collect();
        Ok(indices.into_iter().map(|i| cdfs[i].take().unwrap()).collect())
    }

    fn serialize<W: Write>(
        &self,
        out: &mut KryoOutput<W>,
        groups: &[(Option<&str>, Option<&str>)],
        contigs: &[(Option<&str>, i32)],
    ) -> std::io::Result<()> {
        out.writeInt(0)?; // CalcMetadataSpark supplies an empty cross-contig ignore set.
        out.writeInt(groups.len() as i32)?;
        for &(id, library) in groups {
            out.writeString(id)?;
            out.writeString(library)?;
        }
        out.writeInt(contigs.len() as i32)?;
        for &(name, id) in contigs {
            out.writeString(name)?;
            out.writeInt(id)?;
        }
        out.writeLong(self.nReads)?;
        out.writeInt(self.avgReadLen)?;
        out.writeLong(self.header.getSequenceDictionary().getReferenceLength())?;
        out.writeLong(self.maxReadsInPartition)?;
        out.writeFloat(self.coverage)?;
        out.writeFloat(self.meanBaseQuality)?;
        out.writeInt(self.partitions.len() as i32)?;
        for p in &self.partitions {
            let (a, b) = p.first.unwrap_or((i32::MAX, -1));
            let (c, d) = p.last.unwrap_or((i32::MAX, -1));
            for v in [a, b, c, d, p.span] {
                out.writeInt(v)?;
            }
        }
        out.writeInt(self.libraries.len() as i32)?;
        for (key, lib) in &self.libraries {
            out.writeString(key.as_deref())?;
            let cdf = &lib.fragmentSizeCDF;
            out.writeInt(cdf.cdfFractions.len() as i32)?;
            for &p in &cdf.cdfFractions {
                out.writeFloat(p)?;
            }
            out.writeLong(cdf.nCounts)?;
            out.writeFloat(lib.coverage)?;
            out.writeFloat(lib.meanBaseQuality)?;
            out.writeLong(lib.nReads)?;
            out.writeFloat(lib.readStartFrequency)?;
        }
        Ok(())
    }

    pub(crate) fn writeBinary(&self, path: &str) -> HtsResult<()> {
        // Header maps must use the original HashMap encounter order.
        fn entries<'a, V: Copy>(
            pairs: impl ExactSizeIterator<Item = (Option<&'a str>, V)>,
        ) -> HtsResult<Vec<(Option<&'a str>, V)>> {
            use rupicard_jdk::java::util::hash_map::HashMap;
            let unsupported =
                |_| Failure(69, "Metadata header requires Java tree bin ordering".into());
            let mut map = HashMap::withCapacity((pairs.len() * 4 / 3 + 1) as i32)
                .map_err(|_| user("Invalid metadata map size"))?;
            for (name, value) in pairs {
                map.put(name, value).map_err(unsupported)?;
            }
            Ok(map
                .entrySet()
                .map_err(unsupported)?
                .map(|(k, v)| (*k, *v))
                .collect())
        }
        let groups = entries(
            self.header
                .getReadGroups()
                .iter()
                .map(|g| (g.getId(), g.getLibrary())),
        )?;
        let contigs = entries(
            self.header
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .enumerate()
                .map(|(i, s)| (s.getSequenceName(), i as i32)),
        )?;
        let io = |_| user(format!("Can't create output file {path}"));
        let file = std::fs::File::create(path).map_err(io)?;
        let mut out = KryoOutput::new(file);
        self.serialize(&mut out, &groups, &contigs).map_err(io)?;
        // CalcMetadataSpark.runTool closes only FileOutputStream. Kryo's
        // pending buffer is absent from that CLI artifact. This is NOT the
        // separate, fully flushed ReadMetadata.Serializer.writeStandalone.
        if out.used != 0 {
            eprintln!("WARN  CalcMetadataSpark - GATK 4.7.0.0 binary output omits the final Kryo buffer. Use text output for readable metadata.");
        }
        Ok(())
    }
}
