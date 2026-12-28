//! Aligned assembly records, their Spark Kryo encoding, and local output.
#![allow(non_snake_case)]

use crate::{
    bwa_mem_alignment::BwaMemAlignment,
    bwa_mem_alignment_utils::recordsForViews,
    failure::{Failure, HtsResult},
    gatk_spark_tool::createFile,
    queryname_sam::{exception, sam_error},
    sam_record_serializer::readString,
    sv_aligned_assembly::{fixed, javaLength, readCount, readInt, underflow},
    sv_annotation_utils::{
        getSamRecordComparator, getSampleId, GATKSV_CONTIG_ALIGNMENTS_READ_GROUP_ID,
    },
    sv_file_utils::writeSAMFileWith,
    sv_interval::SVInterval,
    sv_read_metadata::KryoOutput,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord, SAMRecord, SortOrder};
use std::{
    collections::HashMap,
    io::{self, BufWriter, Read, Write},
    sync::Arc,
};

/// A connection refers to its target by position in this assembly. Kryo uses
/// this same identity when it rebuilds the graph after reading all contigs.
pub struct Connection {
    pub target: usize,
    pub overlapLen: i32,
    pub isRC: bool,
    pub isTargetRC: bool,
}

pub struct Contig {
    pub sequence: Vec<u8>,
    pub perBaseCoverage: Option<Vec<u8>>,
    pub nSupportingReads: i32,
    pub connections: Vec<Connection>,
}

/// Own the three optional strings independently of the input buffer. This
/// preserves null tags and the distinction between a null and an empty CIGAR.
pub struct Alignment {
    fields: BwaMemAlignment<'static>,
    cigar: Option<String>,
    mdTag: Option<String>,
    xaTag: Option<String>,
}

impl Alignment {
    pub fn fromAlignment(alignment: BwaMemAlignment<'_>) -> Self {
        Self {
            fields: BwaMemAlignment {
                cigar: None,
                mdTag: None,
                xaTag: None,
                ..alignment
            },
            cigar: alignment.cigar.map(str::to_owned),
            mdTag: alignment.mdTag.map(str::to_owned),
            xaTag: alignment.xaTag.map(str::to_owned),
        }
    }

    pub fn asAlignment(&self) -> BwaMemAlignment<'_> {
        BwaMemAlignment {
            cigar: self.cigar.as_deref(),
            mdTag: self.mdTag.as_deref(),
            xaTag: self.xaTag.as_deref(),
            ..self.fields
        }
    }
}

enum Disposition {
    Failed(String),
    Assembled {
        contigs: Vec<Contig>,
        alignments: Vec<Vec<Alignment>>,
    },
}

pub struct AlignedAssemblyOrExcuse {
    assemblyId: i32,
    secondsInAssembly: i32,
    disposition: Disposition,
}

impl AlignedAssemblyOrExcuse {
    pub fn failure(assemblyId: i32, errorMessage: impl Into<String>) -> Self {
        Self {
            assemblyId,
            secondsInAssembly: 0,
            disposition: Disposition::Failed(errorMessage.into()),
        }
    }

    pub fn new(
        assemblyId: i32,
        assembly: Vec<Contig>,
        secondsInAssembly: i32,
        contigAlignments: Vec<Vec<Alignment>>,
    ) -> HtsResult<Self> {
        if assembly.len() != contigAlignments.len() {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Number of contigs in assembly doesn't match length of list of alignments.",
            ));
        }
        // Unlike a Java List reference, Contig::connections cannot be null.
        Ok(Self {
            assemblyId,
            secondsInAssembly,
            disposition: Disposition::Assembled {
                contigs: assembly,
                alignments: contigAlignments,
            },
        })
    }

    pub fn getSecondsInAssembly(&self) -> i32 {
        self.secondsInAssembly
    }
    pub fn getAssemblyId(&self) -> i32 {
        self.assemblyId
    }
    pub fn getErrorMessage(&self) -> Option<&str> {
        match &self.disposition {
            Disposition::Failed(message) => Some(message),
            Disposition::Assembled { .. } => None,
        }
    }
    pub fn isNotFailure(&self) -> bool {
        matches!(&self.disposition, Disposition::Assembled { .. })
    }
    pub fn getAssembly(&self) -> Option<&[Contig]> {
        match &self.disposition {
            Disposition::Assembled { contigs, .. } => Some(contigs),
            Disposition::Failed(_) => None,
        }
    }
    pub fn getContigAlignments(&self) -> Option<&[Vec<Alignment>]> {
        match &self.disposition {
            Disposition::Assembled { alignments, .. } => Some(alignments),
            Disposition::Failed(_) => None,
        }
    }
    pub fn formatAssemblyID(assemblyId: i32) -> String {
        format!("asm{assemblyId:06}")
    }
    fn formatContigID(contigIdx: i32) -> String {
        format!("tig{contigIdx:05}")
    }
    pub fn formatContigName(assemblyId: i32, contigIdx: i32) -> String {
        format!(
            "{}:{}",
            Self::formatAssemblyID(assemblyId),
            Self::formatContigID(contigIdx)
        )
    }

    fn writeContig(contig: &Contig, output: &mut KryoOutput<impl Write>) -> io::Result<()> {
        output.writeInt(javaLength(contig.sequence.len())?)?;
        output.writeBytes(&contig.sequence)?;
        output.writeBytes(&[u8::from(contig.perBaseCoverage.is_some())])?;
        if let Some(coverage) = &contig.perBaseCoverage {
            output.writeBytes(coverage)?;
        }
        output.writeInt(contig.nSupportingReads)
    }

    fn writeConnection(
        connection: &Connection,
        output: &mut KryoOutput<impl Write>,
    ) -> io::Result<()> {
        output.writeInt(javaLength(connection.target)?)?;
        output.writeInt(connection.overlapLen)?;
        output.writeBytes(&[u8::from(connection.isRC), u8::from(connection.isTargetRC)])
    }

    fn writeAlignment(
        a: BwaMemAlignment<'_>,
        output: &mut KryoOutput<impl Write>,
    ) -> io::Result<()> {
        for value in [
            a.samFlag,
            a.refId,
            a.refStart,
            a.refEnd,
            a.seqStart,
            a.seqEnd,
            a.mapQual,
            a.nMismatches,
            a.alignerScore,
            a.suboptimalScore,
        ] {
            output.writeInt(value)?;
        }
        output.writeString(a.cigar)?;
        output.writeString(a.mdTag)?;
        output.writeString(a.xaTag)?;
        output.writeInt(a.mateRefId)?;
        output.writeInt(a.mateRefStart)?;
        output.writeInt(a.templateLen)
    }

    pub fn serialize(&self, stream: impl Write) -> io::Result<()> {
        let mut output = KryoOutput::new(stream);
        output.writeInt(self.assemblyId)?;
        output.writeString(self.getErrorMessage())?;
        output.writeInt(self.secondsInAssembly)?;
        if let Disposition::Assembled {
            contigs,
            alignments,
        } = &self.disposition
        {
            output.writeInt(javaLength(contigs.len())?)?;
            for contig in contigs {
                Self::writeContig(contig, &mut output)?;
            }
            for contig in contigs {
                output.writeInt(javaLength(contig.connections.len())?)?;
                for connection in &contig.connections {
                    if connection.target >= contigs.len() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "Invalid contig connection target",
                        ));
                    }
                    Self::writeConnection(connection, &mut output)?;
                }
            }
            for list in alignments {
                output.writeInt(javaLength(list.len())?)?;
                for alignment in list {
                    Self::writeAlignment(alignment.asAlignment(), &mut output)?;
                }
            }
        }
        output.flush()
    }

    fn readContig(input: &mut impl Read) -> HtsResult<Contig> {
        let length = readInt(input)?;
        let n = usize::try_from(length)
            .map_err(|_| exception("java.lang.NegativeArraySizeException", length))?;
        let sequence = readBytes(input, n)?;
        let perBaseCoverage = if fixed::<1>(input)?[0] == 1 {
            Some(readBytes(input, n)?)
        } else {
            None
        };
        let nSupportingReads = readInt(input)?;
        Ok(Contig {
            sequence,
            perBaseCoverage,
            nSupportingReads,
            connections: Vec::new(),
        })
    }
    fn readConnection(input: &mut impl Read, nContigs: usize) -> HtsResult<Connection> {
        let id = readInt(input)?;
        let target = id as usize;
        if target >= nContigs {
            return Err(exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {id} out of bounds for length {nContigs}"),
            ));
        }
        Ok(Connection {
            target,
            overlapLen: readInt(input)?,
            isRC: fixed::<1>(input)?[0] == 1,
            isTargetRC: fixed::<1>(input)?[0] == 1,
        })
    }
    fn readAlignment(input: &mut impl Read) -> HtsResult<Alignment> {
        let samFlag = readInt(input)?;
        let refId = readInt(input)?;
        let refStart = readInt(input)?;
        let refEnd = readInt(input)?;
        let seqStart = readInt(input)?;
        let seqEnd = readInt(input)?;
        let mapQual = readInt(input)?;
        let nMismatches = readInt(input)?;
        let alignerScore = readInt(input)?;
        let suboptimalScore = readInt(input)?;
        let cigar = readString(input)?;
        let mdTag = readString(input)?;
        let xaTag = readString(input)?;
        let fields = BwaMemAlignment {
            samFlag,
            refId,
            refStart,
            refEnd,
            seqStart,
            seqEnd,
            mapQual,
            nMismatches,
            alignerScore,
            suboptimalScore,
            cigar: None,
            mdTag: None,
            xaTag: None,
            mateRefId: readInt(input)?,
            mateRefStart: readInt(input)?,
            templateLen: readInt(input)?,
        };
        Ok(Alignment {
            fields,
            cigar,
            mdTag,
            xaTag,
        })
    }

    /// Consume exactly one Kryo record. Subsequent records remain in the stream.
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let assemblyId = readInt(input)?;
        let errorMessage = readString(input)?;
        let secondsInAssembly = readInt(input)?;
        let disposition = if let Some(message) = errorMessage {
            Disposition::Failed(message)
        } else {
            let n = readCount(input)?;
            let mut contigs = Vec::with_capacity(n.min(128));
            for _ in 0..n {
                contigs.push(Self::readContig(input)?);
            }
            for contig in &mut contigs {
                let count = readCount(input)?;
                contig.connections.reserve(count.min(128));
                for _ in 0..count {
                    contig.connections.push(Self::readConnection(input, n)?);
                }
            }
            let mut alignments = Vec::with_capacity(n);
            for _ in 0..n {
                let count = readCount(input)?;
                let mut list = Vec::with_capacity(count.min(128));
                for _ in 0..count {
                    list.push(Self::readAlignment(input)?);
                }
                alignments.push(list);
            }
            Disposition::Assembled {
                contigs,
                alignments,
            }
        };
        Ok(Self {
            assemblyId,
            secondsInAssembly,
            disposition,
        })
    }

    pub fn toSAMStreamForAlignmentsOfThisAssembly<'a>(
        &'a self,
        header: &'a Arc<SAMFileHeader>,
        refNames: &'a [String],
        contigAlignmentsReadGroup: &'a SAMReadGroupRecord,
    ) -> HtsResult<impl Iterator<Item = HtsResult<SAMRecord>> + 'a> {
        let Disposition::Assembled { contigs, alignments } = &self.disposition else {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        };
        let mut groups = contigs.iter().zip(alignments).enumerate();
        let mut current = None;
        // Preserve flatMap laziness. Formatting and tag generation for the
        // next contig must not run if the consumer stops after this one.
        Ok(std::iter::from_fn(move || loop {
            if let Some(record) = current.as_mut().and_then(Iterator::next) {
                return Some(record);
            }
            let (idx, (contig, list)) = groups.next()?;
            if list.is_empty() {
                continue;
            }
            let records = recordsForViews(
                Self::formatContigName(self.assemblyId, idx as i32),
                &contig.sequence,
                list.iter().map(Alignment::asAlignment),
                header,
                refNames,
                Some(contigAlignmentsReadGroup),
            );
            match records {
                Ok(iter) => current = Some(iter),
                Err(error) => return Some(Err(error)),
            }
        }))
    }

    pub fn writeIntervalFile(
        intervalFile: &str,
        header: &SAMFileHeader,
        intervals: &[SVInterval],
        intervalDispositions: &[Self],
    ) -> HtsResult<()> {
        // Java HashMap.put keeps the final disposition for a repeated interval.
        let resultsMap: HashMap<_, _> = intervalDispositions
            .iter()
            .map(|a| (a.assemblyId, a))
            .collect();
        let contigs = header.getSequenceDictionary().getSequences();
        let mut writer = BufWriter::new(createFile(intervalFile)?);
        let ioFailure =
            |_: io::Error| Failure(2, format!("Can't write intervals file {intervalFile}"));
        for (idx, &interval) in intervals.iter().enumerate() {
            let contig = interval.getContig();
            let name = contigs
                .get(contig as usize)
                .ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {contig} out of bounds for length {}", contigs.len()),
                    )
                })?
                .getSequenceName()
                .unwrap_or("null");
            write!(
                writer,
                "{idx}\t{name}:{}-{}\t",
                interval.getStart(),
                interval.getEnd()
            )
            .map_err(ioFailure)?;
            match resultsMap.get(&(idx as i32)) {
                None => writeln!(writer, "unknown"),
                Some(a) => match &a.disposition {
                    Disposition::Failed(message) => writeln!(writer, "{message}"),
                    Disposition::Assembled { contigs, .. } => writeln!(
                        writer,
                        "produced {} contigs in {} secs.",
                        contigs.len(),
                        a.secondsInAssembly
                    ),
                },
            }
            .map_err(ioFailure)?;
        }
        writer.flush().map_err(ioFailure)
    }

    pub fn writeAssemblySAMFile(
        outputAssembliesFile: &str,
        alignedAssemblyOrExcuseList: &[Self],
        header: &SAMFileHeader,
        assemblyAlnSortOrder: SortOrder,
    ) -> HtsResult<()> {
        let sampleId = getSampleId(header)?;
        let mut group = SAMReadGroupRecord::new(GATKSV_CONTIG_ALIGNMENTS_READ_GROUP_ID);
        group.setSample(sampleId);
        let mut clean = SAMFileHeader::new();
        clean.setSequenceDictionary(header.getSequenceDictionary().clone());
        clean
            .addReadGroup(group.clone())
            .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
        clean.setSortOrder(assemblyAlnSortOrder);
        let clean = Arc::new(clean);
        let comparator = getSamRecordComparator(assemblyAlnSortOrder)?;
        let refNames = clean
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .map(|s| s.getSequenceName().unwrap_or("null").to_owned())
            .collect::<Vec<_>>();
        let sorted = || {
            let mut records = Vec::new();
            for assembly in alignedAssemblyOrExcuseList.iter().filter(|a| a.isNotFailure()) {
                for record in assembly.toSAMStreamForAlignmentsOfThisAssembly(
                    &clean, &refNames, &group,
                )? {
                    records.push(record?);
                }
            }
            // Java Stream.sorted preserves encounter order for equal keys.
            let mut error = None;
            records.sort_by(|a, b| match comparator.compare(a, b) {
                Ok(order) => order.cmp(&0),
                Err(e) => {
                    error.get_or_insert_with(|| sam_error(e));
                    std::cmp::Ordering::Equal
                }
            });
            match error {
                Some(e) => Err(e),
                None => Ok(records),
            }
        };
        writeSAMFileWith(outputAssembliesFile, sorted, Arc::clone(&clean), true)
    }
}

fn readBytes(input: &mut impl Read, n: usize) -> HtsResult<Vec<u8>> {
    let mut bytes = Vec::with_capacity(n.min(8192));
    input
        .take(n as u64)
        .read_to_end(&mut bytes)
        .map_err(|e| Failure(3, e.to_string()))?;
    if bytes.len() != n {
        return Err(underflow());
    }
    Ok(bytes)
}

pub struct Serializer;
impl Serializer {
    pub fn write(output: &mut impl Write, value: &AlignedAssemblyOrExcuse) -> io::Result<()> {
        value.serialize(output)
    }
    pub fn read(input: &mut impl Read) -> HtsResult<AlignedAssemblyOrExcuse> {
        AlignedAssemblyOrExcuse::deserialize(input)
    }
}
