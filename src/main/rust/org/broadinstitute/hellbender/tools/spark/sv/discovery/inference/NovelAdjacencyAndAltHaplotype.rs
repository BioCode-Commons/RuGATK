//! Inferred novel adjacency, alternate haplotype and original event decisions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_breakpoint_complications::{
        BreakpointComplications, ComplicationKind, DuplicationAnnotation,
    },
    sv_breakpoints_inference::BreakpointsInference,
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

#[derive(Clone, Debug)]
pub struct NovelAdjacencyAndAltHaplotype {
    leftJustifiedLeftRefLoc: SimpleInterval,
    leftJustifiedRightRefLoc: SimpleInterval,
    strandSwitch: StrandSwitch,
    complication: std::sync::Arc<BreakpointComplications>,
    kind: TypeInferredFromSimpleChimera,
    altHaplotypeSequence: Option<Vec<u8>>,
}

pub(crate) fn failure(class: &str, message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("{class}: {message}"))
}
impl NovelAdjacencyAndAltHaplotype {
    pub fn new(
        left: SimpleInterval,
        right: SimpleInterval,
        strandSwitch: StrandSwitch,
        complication: BreakpointComplications,
        kind: TypeInferredFromSimpleChimera,
        altHaplotypeSequence: Option<Vec<u8>>,
    ) -> Self {
        Self {
            leftJustifiedLeftRefLoc: left,
            leftJustifiedRightRefLoc: right,
            strandSwitch,
            complication: std::sync::Arc::new(complication),
            kind,
            altHaplotypeSequence,
        }
    }
    pub fn fromChimera(
        chimera: &SimpleChimera,
        sequence: &[u8],
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let infer = || {
            let inferred = BreakpointsInference::getInferenceClass(chimera, sequence, dictionary)?;
            let (left, right) = inferred.getLeftJustifiedBreakpoints()?;
            let kind = chimera.inferType(dictionary)?;
            Ok(Self::new(
                left,
                right,
                chimera.strandSwitch,
                inferred.complications,
                kind,
                Some(inferred.altHaplotypeSequence),
            ))
        };
        infer().map_err(|error: Failure| {
            if error.1.starts_with("java.lang.IllegalArgumentException:") {
                failure("org.broadinstitute.hellbender.exceptions.GATKException",
                    format!("Erred when inferring breakpoint location and event type from chimeric alignment:\n{chimera}\nCaused by: {}", error.1))
            } else { error }
        })
    }
    pub fn getLeftJustifiedLeftRefLoc(&self) -> &SimpleInterval {
        &self.leftJustifiedLeftRefLoc
    }
    pub fn getLeftJustifiedRightRefLoc(&self) -> &SimpleInterval {
        &self.leftJustifiedRightRefLoc
    }
    pub fn getStrandSwitch(&self) -> StrandSwitch {
        self.strandSwitch
    }
    pub fn getComplication(&self) -> &BreakpointComplications {
        &self.complication
    }
    pub fn getTypeInferredFromSimpleChimera(&self) -> TypeInferredFromSimpleChimera {
        self.kind
    }
    pub fn getAltHaplotypeSequence(&self) -> Option<&[u8]> {
        self.altHaplotypeSequence.as_deref()
    }
    pub fn hasInsertedSequence(&self) -> bool {
        !self
            .complication
            .getInsertedSequenceForwardStrandRep()
            .is_empty()
    }
    pub fn hasDuplicationAnnotation(&self) -> bool {
        self.complication.hasDuplicationAnnotation()
    }
    pub fn getDistanceBetweenNovelAdjacencies(&self) -> i32 {
        if self.leftJustifiedLeftRefLoc.getContig() == self.leftJustifiedRightRefLoc.getContig() {
            self.leftJustifiedRightRefLoc
                .getEnd()
                .wrapping_sub(self.leftJustifiedLeftRefLoc.getStart())
        } else {
            -1
        }
    }
    pub fn isCandidateForFatInsertion(&self) -> bool {
        self.kind == TypeInferredFromSimpleChimera::RPL
            && self
                .leftJustifiedRightRefLoc
                .getEnd()
                .wrapping_sub(self.leftJustifiedLeftRefLoc.getStart())
                < 50
    }
    pub fn getIntervalForFatInsertion(&self) -> HtsResult<SimpleInterval> {
        if self.isCandidateForFatInsertion() {
            SimpleInterval::new(
                Some(self.leftJustifiedLeftRefLoc.getContig()),
                self.leftJustifiedLeftRefLoc.getStart(),
                self.leftJustifiedRightRefLoc.getEnd(),
            )
            .map_err(|e| failure("java.lang.IllegalArgumentException", e))
        } else {
            Err(failure("java.lang.UnsupportedOperationException", format!("trying to get interval from a novel adjacency that is not a fat insertion: {self}")))
        }
    }
    pub(crate) fn smallDuplication(&self) -> HtsResult<&DuplicationAnnotation> {
        if !matches!(
            self.complication.kind,
            ComplicationKind::SmallDuplicationWithPreciseDupRange
                | ComplicationKind::SmallDuplicationWithImpreciseDupRange
        ) {
            return Err(failure(
                "java.lang.ClassCastException",
                format!(
                    "{} cannot be cast to SmallDuplicationBreakpointComplications",
                    self.complication.kind.className()
                ),
            ));
        }
        self.complication.duplication.as_ref().ok_or_else(|| {
            failure(
                "java.lang.NullPointerException",
                "missing duplication annotation",
            )
        })
    }
    pub fn getLengthForDupTandemExpansion(&self) -> HtsResult<i32> {
        let duplication = self.smallDuplication()?;
        if self.complication.isDupContraction() {
            return Err(failure(
                "java.lang.UnsupportedOperationException",
                format!("Trying to extract length from a duplication contraction: {self}"),
            ));
        }
        // Java String.length counts UTF-16 units; all integer operations wrap.
        let inserted = self
            .complication
            .getInsertedSequenceForwardStrandRep()
            .encode_utf16()
            .count() as i32;
        Ok(inserted.wrapping_add(
            duplication
                .repeatNumOnCtg
                .wrapping_sub(duplication.repeatNumOnRef)
                .wrapping_mul(duplication.repeatUnitRefSpan.size()),
        ))
    }
}
impl std::fmt::Display for NovelAdjacencyAndAltHaplotype {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}\t{}\t{:?}\t{}",
            self.leftJustifiedLeftRefLoc.toString(),
            self.leftJustifiedRightRefLoc.toString(),
            self.strandSwitch,
            self.complication
        )
    }
}

pub enum InferredSvType {
    Deletion(crate::simple_sv_type::Deletion),
    Insertion(crate::simple_sv_type::Insertion),
    DuplicationTandem(crate::simple_sv_type::DuplicationTandem),
    DuplicationInverted(crate::simple_sv_type::DuplicationInverted),
    Breakend(crate::sv_break_end_type::BreakEndVariantType),
}
impl std::ops::Deref for InferredSvType {
    type Target = crate::sv_type::SvType;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Deletion(v) => &**v,
            Self::Insertion(v) => &**v,
            Self::DuplicationTandem(v) => &**v,
            Self::DuplicationInverted(v) => &**v,
            Self::Breakend(v) => &**v,
        }
    }
}
impl NovelAdjacencyAndAltHaplotype {
    pub fn toSimpleOrBNDTypes(
        &self,
        reference: &mut crate::sv_break_end_type::ReferenceReader<'_>,
    ) -> HtsResult<Vec<InferredSvType>> {
        use crate::simple_sv_type::{Deletion, DuplicationInverted, DuplicationTandem, Insertion};
        use crate::sv_break_end_type::{BreakEndKind, BreakEndVariantType};
        use TypeInferredFromSimpleChimera::*;
        let bnd = match self.kind {
            INTER_CHR_STRAND_SWITCH_55
            | INTER_CHR_STRAND_SWITCH_33
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER => {
                Some(BreakEndKind::InterChromosome)
            }
            INTRA_CHR_REF_ORDER_SWAP => Some(BreakEndKind::IntraChromosomeRefOrderSwap),
            INTRA_CHR_STRAND_SWITCH_55 | INTRA_CHR_STRAND_SWITCH_33
                if !self.hasDuplicationAnnotation() =>
            {
                Some(if self.strandSwitch == StrandSwitch::FORWARD_TO_REVERSE {
                    BreakEndKind::IntraChromosomalStrandSwitch55
                } else {
                    BreakEndKind::IntraChromosomalStrandSwitch33
                })
            }
            _ => None,
        };
        if let Some(kind) = bnd {
            let (first, second) = BreakEndVariantType::getOrderedMates(kind, self, reference)?;
            return Ok(vec![
                InferredSvType::Breakend(first),
                InferredSvType::Breakend(second),
            ]);
        }
        Ok(match self.kind {
            INTRA_CHR_STRAND_SWITCH_55 | INTRA_CHR_STRAND_SWITCH_33 => vec![InferredSvType::DuplicationInverted(DuplicationInverted::new(self, reference)?)],
            SIMPLE_DEL | DEL_DUP_CONTRACTION => vec![InferredSvType::Deletion(Deletion::new(self, reference)?)],
            SIMPLE_INS => vec![InferredSvType::Insertion(Insertion::new(self, reference)?)],
            RPL if self.isCandidateForFatInsertion() => vec![InferredSvType::Insertion(Insertion::new(self, reference)?)],
            RPL => {
                let deletion = InferredSvType::Deletion(Deletion::new(self, reference)?);
                if self.complication.getInsertedSequenceForwardStrandRep().encode_utf16().count() < 50 { vec![deletion] }
                else { vec![deletion, InferredSvType::Insertion(Insertion::new(self, reference)?)] }
            },
            SMALL_DUP_EXPANSION | SMALL_DUP_CPX => {
                let expected = if self.kind == SMALL_DUP_EXPANSION { ComplicationKind::SmallDuplicationWithPreciseDupRange }
                               else { ComplicationKind::SmallDuplicationWithImpreciseDupRange };
                if self.complication.kind != expected {
                    return Err(failure("java.lang.ClassCastException", format!("{} cannot be cast to {}", self.complication.kind.className(), expected.className())));
                }
                if self.kind == SMALL_DUP_CPX && self.complication.isDupContraction() {
                    vec![InferredSvType::Deletion(Deletion::new(self, reference)?)]
                } else if self.smallDuplication()?.repeatUnitRefSpan.size() < 50 {
                    vec![InferredSvType::Insertion(Insertion::new(self, reference)?)]
                } else { vec![InferredSvType::DuplicationTandem(DuplicationTandem::new(self, reference)?)] }
            },
            _ => return Err(failure("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException", "Inferred type not recognized")),
        })
    }
    pub fn toSimpleOrBNDTypesFromSource(
        &self,
        reference: &impl crate::reference_spark_source::ReferenceSparkSource,
    ) -> HtsResult<Vec<InferredSvType>> {
        self.toSimpleOrBNDTypes(&mut |window| Ok(reference.getBases(window)?.as_ref().to_vec()))
    }
    pub fn toSimpleOrBNDTypesInContext(
        &self,
        reference: &mut crate::reference_context_native::ReferenceContext,
    ) -> HtsResult<Vec<InferredSvType>> {
        self.toSimpleOrBNDTypes(&mut |window| {
            Ok(
                crate::basic_reference::BasicReference::getBases(&mut *reference, window)?
                    .as_ref()
                    .to_vec(),
            )
        })
    }
}

// The inferred event type is deliberately absent from original equality/hash.
impl PartialEq for NovelAdjacencyAndAltHaplotype {
    fn eq(&self, other: &Self) -> bool {
        self.leftJustifiedLeftRefLoc == other.leftJustifiedLeftRefLoc
            && self.leftJustifiedRightRefLoc == other.leftJustifiedRightRefLoc
            && self.strandSwitch == other.strandSwitch
            && self.complication == other.complication
            && self.altHaplotypeSequence == other.altHaplotypeSequence
    }
}
impl Eq for NovelAdjacencyAndAltHaplotype {}
impl NovelAdjacencyAndAltHaplotype {
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }
    pub fn hashCode(&self) -> HtsResult<i32> {
        let array = self.altHaplotypeSequence.as_ref().map_or(0, |bytes| {
            bytes.iter().fold(1i32, |h, &b| {
                h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
            })
        });
        Ok(self
            .leftJustifiedLeftRefLoc
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.leftJustifiedRightRefLoc.hashCode())
            .wrapping_mul(31)
            .wrapping_add(self.strandSwitch as i32)
            .wrapping_mul(31)
            .wrapping_add(self.complication.hashCode()?)
            .wrapping_mul(31)
            .wrapping_add(array))
    }
}
impl InferredSvType {
    pub fn equals(&self, other: Option<&Self>) -> HtsResult<bool> {
        let Some(other) = other else { return Ok(false) };
        match (self, other) {
            (Self::Deletion(a), Self::Deletion(b)) => a.equals(Some(b)),
            (Self::Insertion(a), Self::Insertion(b)) => a.equals(Some(b)),
            (Self::DuplicationTandem(a), Self::DuplicationTandem(b)) => a.equals(Some(b)),
            (Self::DuplicationInverted(a), Self::DuplicationInverted(b)) => a.equals(Some(b)),
            (Self::Breakend(a), Self::Breakend(b)) => a.equals(Some(b)),
            _ => Ok(false),
        }
    }
    pub fn hashCode(&self) -> HtsResult<i32> {
        if let Self::Breakend(bnd) = self {
            bnd.hashCode()
        } else {
            std::ops::Deref::deref(self).hashCode()
        }
    }
}

/// Class registrations, unregistered class-name IDs and object references for
/// the nested Kryo class-and-object payload. Default settings match new Kryo().
/// An enclosing graph supplies the same context, disables automatic reset and
/// reserves its own reference slots before invoking this component serializer.
pub struct KryoContext {
    pub references: bool,
    pub autoReset: bool,
    registrations: Vec<(ComplicationKind, i32)>,
    // Unregistered class IDs belong to independent reader and writer tables.
    // A graph may reuse this context for both directions before reset.
    writeNames: Vec<Option<ComplicationKind>>,
    readNames: Vec<Option<ComplicationKind>>,
    written: Vec<Option<std::sync::Arc<BreakpointComplications>>>,
    read: Vec<Option<std::sync::Arc<BreakpointComplications>>>,
}
impl Default for KryoContext {
    fn default() -> Self {
        Self::new(true, true)
    }
}
impl KryoContext {
    pub fn new(references: bool, autoReset: bool) -> Self {
        Self {
            references,
            autoReset,
            registrations: vec![],
            writeNames: vec![],
            readNames: vec![],
            written: vec![],
            read: vec![],
        }
    }
    pub fn register(&mut self, kind: ComplicationKind, id: i32) -> HtsResult<()> {
        if id < 0 {
            return Err(failure(
                "java.lang.IllegalArgumentException",
                format!("id must be >= 0: {id}"),
            ));
        }
        if let Some((_, old)) = self.registrations.iter_mut().find(|(k, _)| *k == kind) {
            *old = id;
        } else {
            self.registrations.push((kind, id));
        }
        Ok(())
    }
    pub fn reset(&mut self) {
        self.writeNames.clear();
        self.readNames.clear();
        self.written.clear();
        self.read.clear();
    }
    pub fn reserveWriteReference(&mut self) {
        self.written.push(None);
    }
    pub fn reserveReadReference(&mut self) {
        self.read.push(None);
    }
    pub fn reserveWriteClassName(&mut self) {
        self.writeNames.push(None);
    }
    pub fn reserveReadClassName(&mut self) {
        self.readNames.push(None);
    }
    fn writeComplication(
        &mut self,
        output: &mut impl std::io::Write,
        value: &std::sync::Arc<BreakpointComplications>,
    ) -> HtsResult<()> {
        let result = (|| {
            if let Some((_, id)) = self.registrations.iter().find(|(k, _)| *k == value.kind) {
                writeVarInt(output, id.wrapping_add(2) as u32)?;
            } else {
                writeVarInt(output, 1)?;
                if let Some(id) = self.writeNames.iter().position(|k| *k == Some(value.kind)) {
                    writeVarInt(output, id as u32)?;
                } else {
                    writeVarInt(output, self.writeNames.len() as u32)?;
                    self.writeNames.push(Some(value.kind));
                    let mut out = crate::sv_read_metadata::KryoOutput::new(&mut *output);
                    out.writeString(Some(&format!("org.broadinstitute.hellbender.tools.spark.sv.discovery.inference.BreakpointComplications${}",value.kind.className()))).map_err(codecIo)?;
                    out.flush().map_err(codecIo)?;
                }
            }
            if self.references {
                if let Some(id) = self.written.iter().position(|old| {
                    old.as_ref()
                        .is_some_and(|old| std::sync::Arc::ptr_eq(old, value))
                }) {
                    writeVarInt(output, (id as u32).wrapping_add(2))?;
                    return Ok(());
                }
                self.written.push(Some(value.clone()));
                writeVarInt(output, 1)?;
            }
            value.serialize(output)
        })();
        if self.autoReset {
            self.reset();
        }
        result
    }
    fn readComplication(
        &mut self,
        input: &mut impl std::io::Read,
    ) -> HtsResult<std::sync::Arc<BreakpointComplications>> {
        let result = (|| {
            let code = readVarInt(input)?;
            let kind = if code == 1 {
                let id = readVarInt(input)? as usize;
                if let Some(kind) = self.readNames.get(id) {
                    (*kind).ok_or_else(|| failure("com.esotericsoftware.kryo.KryoException",
                        "Expected a breakpoint complication class"))?
                } else {
                    let name = crate::sam_record_serializer::readString(input)?
                        .ok_or_else(|| failure("java.lang.NullPointerException", "class name"))?;
                    let kind=complicationKinds().into_iter().find(|kind|name==format!("org.broadinstitute.hellbender.tools.spark.sv.discovery.inference.BreakpointComplications${}",kind.className()))
                        .ok_or_else(||failure("com.esotericsoftware.kryo.KryoException",format!("Unable to find class: {name}")))?;
                    if id != self.readNames.len() {
                        return Err(failure(
                            "com.esotericsoftware.kryo.KryoException",
                            "Non-contiguous class name ID",
                        ));
                    }
                    self.readNames.push(Some(kind));
                    kind
                }
            } else if code == 0 {
                return Err(Failure(
                    69,
                    "Null complication object requires a nullable wire representation".into(),
                ));
            } else {
                self.registrations
                    .iter()
                    .find(|(_, id)| *id == (code as i32).wrapping_sub(2))
                    .map(|(k, _)| *k)
                    .ok_or_else(|| {
                        failure(
                            "com.esotericsoftware.kryo.KryoException",
                            format!(
                                "Encountered unregistered class ID: {}",
                                (code as i32).wrapping_sub(2)
                            ),
                        )
                    })?
            };
            if self.references {
                let id = readVarInt(input)?;
                if id != 1 {
                    return self
                        .read
                        .get(id.wrapping_sub(2) as usize)
                        .and_then(Option::as_ref)
                        .cloned()
                        .ok_or_else(|| {
                            failure(
                                "com.esotericsoftware.kryo.KryoException",
                                "Invalid object reference",
                            )
                        });
                }
            }
            let value = std::sync::Arc::new(BreakpointComplications::deserialize(kind, input)?);
            if self.references {
                self.read.push(Some(value.clone()));
            }
            Ok(value)
        })();
        if self.autoReset {
            self.reset();
        }
        result
    }
}
fn complicationKinds() -> [ComplicationKind; 7] {
    use ComplicationKind::*;
    [
        SimpleInsDelOrReplacement,
        SmallDuplicationWithPreciseDupRange,
        SmallDuplicationWithImpreciseDupRange,
        IntraChrStrandSwitch,
        InvertedDuplication,
        IntraChrRefOrderSwap,
        InterChromosome,
    ]
}
fn codecIo(error: std::io::Error) -> Failure {
    Failure(3, error.to_string())
}
fn writeVarInt(out: &mut impl std::io::Write, mut value: u32) -> HtsResult<()> {
    while value >= 128 {
        out.write_all(&[(value as u8) | 128]).map_err(codecIo)?;
        value >>= 7;
    }
    out.write_all(&[value as u8]).map_err(codecIo)
}
pub(crate) fn readVarInt(input: &mut impl std::io::Read) -> HtsResult<u32> {
    let mut value = 0u32;
    for shift in [0, 7, 14, 21, 28] {
        let b = crate::sv_aligned_assembly::fixed::<1>(input)?[0];
        value |= ((b & 127) as u32) << shift;
        if b & 128 == 0 || shift == 28 {
            return Ok(value);
        }
    }
    unreachable!()
}
impl NovelAdjacencyAndAltHaplotype {
    pub fn fromSharedComplication(
        left: SimpleInterval,
        right: SimpleInterval,
        strand: StrandSwitch,
        complication: std::sync::Arc<BreakpointComplications>,
        kind: TypeInferredFromSimpleChimera,
        alt: Option<Vec<u8>>,
    ) -> Self {
        Self {
            leftJustifiedLeftRefLoc: left,
            leftJustifiedRightRefLoc: right,
            strandSwitch: strand,
            complication,
            kind,
            altHaplotypeSequence: alt,
        }
    }
    pub fn sharesComplicationWith(&self, other: &Self) -> bool {
        std::sync::Arc::ptr_eq(&self.complication, &other.complication)
    }
    pub fn serialize(
        &self,
        context: &mut KryoContext,
        writer: &mut impl std::io::Write,
    ) -> HtsResult<()> {
        let mut out = crate::sv_read_metadata::KryoOutput::new(&mut *writer);
        for interval in [
            &self.leftJustifiedLeftRefLoc,
            &self.leftJustifiedRightRefLoc,
        ] {
            out.writeString(Some(interval.getContig()))
                .map_err(codecIo)?;
            out.writeInt(interval.getStart()).map_err(codecIo)?;
            out.writeInt(interval.getEnd()).map_err(codecIo)?;
        }
        out.writeInt(self.strandSwitch as i32).map_err(codecIo)?;
        out.flush().map_err(codecIo)?;
        drop(out);
        context.writeComplication(writer, &self.complication)?;
        let mut out = crate::sv_read_metadata::KryoOutput::new(&mut *writer);
        out.writeInt(self.kind as i32).map_err(codecIo)?;
        out.writeBytes(&[u8::from(self.altHaplotypeSequence.is_none())])
            .map_err(codecIo)?;
        if let Some(sequence) = &self.altHaplotypeSequence {
            out.writeInt(crate::sv_aligned_assembly::javaLength(sequence.len()).map_err(codecIo)?)
                .map_err(codecIo)?;
            out.writeBytes(sequence).map_err(codecIo)?;
        }
        out.flush().map_err(codecIo)
    }
    pub fn deserialize(
        context: &mut KryoContext,
        input: &mut impl std::io::Read,
    ) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{fixed, readInt};
        let mut interval = || -> HtsResult<SimpleInterval> {
            let name = crate::sam_record_serializer::readString(input)?;
            let start = readInt(input)?;
            let end = readInt(input)?;
            SimpleInterval::new(name.as_deref(), start, end)
                .map_err(|e| failure("java.lang.IllegalArgumentException", e))
        };
        let left = interval()?;
        let right = interval()?;
        let ordinal = readInt(input)?;
        let strand = [
            StrandSwitch::NO_SWITCH,
            StrandSwitch::FORWARD_TO_REVERSE,
            StrandSwitch::REVERSE_TO_FORWARD,
        ]
        .get(ordinal as usize)
        .copied()
        .ok_or_else(|| {
            failure(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {ordinal} out of bounds for length 3"),
            )
        })?;
        let complication = context.readComplication(input)?;
        let ordinal = readInt(input)?;
        use TypeInferredFromSimpleChimera::*;
        let kind = [
            SIMPLE_DEL,
            DEL_DUP_CONTRACTION,
            SIMPLE_INS,
            RPL,
            SMALL_DUP_EXPANSION,
            SMALL_DUP_CPX,
            INTRA_CHR_STRAND_SWITCH_55,
            INTRA_CHR_STRAND_SWITCH_33,
            INTRA_CHR_REF_ORDER_SWAP,
            INTER_CHR_STRAND_SWITCH_55,
            INTER_CHR_STRAND_SWITCH_33,
            INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER,
            INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER,
        ]
        .get(ordinal as usize)
        .copied()
        .ok_or_else(|| {
            failure(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {ordinal} out of bounds for length 13"),
            )
        })?;
        let null = fixed::<1>(input)?[0] == 1;
        let alt = if null {
            None
        } else {
            let n = readInt(input)?;
            if n < 0 {
                return Err(failure("java.lang.NegativeArraySizeException", n));
            }
            let mut bytes = Vec::with_capacity((n as usize).min(4096));
            for _ in 0..n {
                bytes.push(fixed::<1>(input)?[0]);
            }
            Some(bytes)
        };
        Ok(Self::fromSharedComplication(
            left,
            right,
            strand,
            complication,
            kind,
            alt,
        ))
    }
}
pub struct Serializer;
impl Serializer {
    pub fn write(
        context: &mut KryoContext,
        writer: &mut impl std::io::Write,
        value: &NovelAdjacencyAndAltHaplotype,
    ) -> HtsResult<()> {
        value.serialize(context, writer)
    }
    pub fn read(
        context: &mut KryoContext,
        input: &mut impl std::io::Read,
    ) -> HtsResult<NovelAdjacencyAndAltHaplotype> {
        NovelAdjacencyAndAltHaplotype::deserialize(context, input)
    }
}
