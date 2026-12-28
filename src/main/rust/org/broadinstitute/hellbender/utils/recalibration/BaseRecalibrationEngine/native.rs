//! Coordinate-preserving first-pass BQSR on native HTSJDK records.
#![allow(non_snake_case)]
use super::{CovariateRows, Finalized};
use crate::{
    base_utils::{basesAreEqual, isRegularBase},
    cigar_builder::CigarBuilder,
    clipping_op_native::{converted, iterElements},
    context_covariate::{getStrandedClippedBytes, ContextCovariate, ContextSize},
    covariate::Covariate,
    covariate_key_cache::CovariateKeyCache,
    cycle_covariate::{CycleCovariate, CycleLimit, ReadCycle},
    event_type::EventType,
    failure::{Failure, HtsResult},
    gatk_report::GATKReport,
    nested_integer_array::NestedIntegerArray,
    per_read_covariate_matrix::{MatrixError, MatrixStorage},
    quantization_info::QuantizationInfo,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_group_covariate::ReadGroupCovariate,
    read_recalibration_info::ReadRecalibrationInfo,
    read_utils_native::{getOriginalBaseQualities, getReadIndexForReferenceCoordinate},
    recal_datum::{DatumError, RecalDatum},
    recal_utils::{computeCovariates, generateReportTables, increment_or_create},
    recalibration_arguments::RecalibrationArgumentCollection,
    recalibration_tables::{ReportKey, ReportTable, TableAccess},
    reference_context_native::ReferenceContext,
    standard_covariate_list::{
        ContextInputs, IndelQualities, QualityInputs, StandardCovariateList, StandardRead,
    },
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMFileHeader, SAMRecord, SAMUtils};
use std::{borrow::Cow, cell::Cell, rc::Rc};
use EventType::{BASE_DELETION, BASE_INSERTION, BASE_SUBSTITUTION};

impl From<MatrixError> for Failure {
    fn from(e: MatrixError) -> Self {
        exception("java.lang.IndexOutOfBoundsException", format!("{e:?}"))
    }
}
enum CovariateError {
    Cycle(CycleLimit),
    Matrix(MatrixError),
}
impl From<CycleLimit> for CovariateError {
    fn from(e: CycleLimit) -> Self {
        Self::Cycle(e)
    }
}
impl From<MatrixError> for CovariateError {
    fn from(e: MatrixError) -> Self {
        Self::Matrix(e)
    }
}
impl From<DatumError> for Failure {
    fn from(e: DatumError) -> Self {
        exception("java.lang.IllegalArgumentException", format!("{e:?}"))
    }
}
impl From<Finalized> for Failure {
    fn from(_: Finalized) -> Self {
        exception(
            "java.lang.IllegalStateException",
            "FinalizeData() has already been called",
        )
    }
}

// Each covariate populates one column across all offsets and event types.
// Store cells individually so a column update never copies unrelated keys.
type Matrix = Rc<[[Cell<i32>; 4]]>;
struct Storage;
impl MatrixStorage for Storage {
    type Cube = Matrix;
    type Plane = (Matrix, usize);
    type Row = [i32; 4];
    type Error = MatrixError;
    fn allocate(&mut self, length: i32, width: i32) -> Result<Matrix, MatrixError> {
        debug_assert_eq!(width, 4);
        Ok(vec![[const { Cell::new(0) }; 4]; 3 * length as usize].into())
    }
    fn plane(&mut self, cube: &Matrix, event: EventType) -> Result<Self::Plane, MatrixError> {
        Ok((Rc::clone(cube), event as usize))
    }
    fn row(&mut self, plane: &Self::Plane, offset: i32) -> Result<Self::Row, MatrixError> {
        Ok(plane.0[3 * offset as usize + plane.1]
            .each_ref()
            .map(Cell::get))
    }
    fn write(
        &mut self,
        cube: &Matrix,
        event: EventType,
        offset: i32,
        index: i32,
        value: i32,
    ) -> Result<(), MatrixError> {
        let target = &cube[3 * offset as usize + event as usize];
        target[index as usize].set(value);
        Ok(())
    }
}
impl CovariateRows for Storage {
    fn key(&mut self, row: &Self::Row, index: i32) -> Result<i32, MatrixError> {
        Ok(row[index as usize])
    }
}

struct Read<'a> {
    group: &'a str,
    bases: &'a [u8],
    quals: &'a [u8],
    ins: &'a [u8],
    del: &'a [u8],
    reverse: bool,
    second: bool,
    tail: i8,
}
impl<'a> StandardRead<String> for Read<'a> {
    type ContextBases = Cow<'a, [u8]>;
    type Error = CovariateError;
    fn length(&mut self) -> Result<i32, Self::Error> {
        Ok(self.bases.len() as i32)
    }
    fn group_identifier(&mut self) -> Result<String, Self::Error> {
        Ok(self.group.to_owned())
    }
    fn quality_inputs(&mut self, record: bool) -> Result<QualityInputs<'_>, Self::Error> {
        Ok(QualityInputs {
            count: self.quals.len() as i32,
            bases: Cow::Borrowed(self.quals),
            indels: record.then_some(IndelQualities {
                insertion: Cow::Borrowed(self.ins),
                deletion: Cow::Borrowed(self.del),
            }),
        })
    }
    fn context_inputs(&mut self) -> Result<ContextInputs<Self::ContextBases>, Self::Error> {
        Ok(ContextInputs {
            original_length: self.length()?,
            stranded_clipped_bases: getStrandedClippedBytes(
                self.bases, self.quals, self.tail, self.reverse,
            ),
        })
    }
    fn context_reverse(&mut self) -> Result<bool, Self::Error> {
        Ok(self.reverse)
    }
    fn cycle_inputs(&mut self) -> Result<ReadCycle, Self::Error> {
        Ok(ReadCycle {
            length: self.length()?,
            reverse: self.reverse,
            second_in_pair: self.second,
        })
    }
}

// StandardCovariateList: 94 quality scores, three EventType values, and
// the two additional covariates (context and cycle).
pub(crate) struct Tables(NestedIntegerArray<RecalDatum, 94, 3, 2>);
impl Tables {
    // RecalibrationTables.inPlaceCombine visits matching leaves before
    // collapsing qualities to read groups. Keep the conversion through
    // getNumMismatches in RecalDatum.combine for fractional BAQ counts.
    pub(crate) fn inPlaceCombine(&mut self, other: Self) {
        fn merge(slot: &mut Option<RecalDatum>, source: RecalDatum) {
            if let Some(datum) = slot {
                datum.combine(&source);
            } else {
                *slot = Some(source);
            }
        }
        for (target, row) in self.0.rowsMut().zip(other.0.rows()) {
            if let Some(score) = row.score {
                merge(&mut target.score, score);
            }
            for (dest, counts) in target.optional.iter_mut().zip(row.optional) {
                for (key, datum) in counts.getAllLeaves() {
                    merge(dest.slot(key), datum);
                }
            }
        }
    }
}
impl TableAccess for Tables {
    type Table = usize;
    type Error = Failure;
    fn getQualityScoreTable(&self) -> usize {
        1
    }
    fn getTable(&self, index: i32) -> HtsResult<usize> {
        Ok(index as usize)
    }
    #[inline]
    fn update(&mut self, table: usize, keys: &[i32], qual: i8, error: f64) -> HtsResult<()> {
        let group = keys[0];
        let q = keys[1];
        if group < 0 || !(0..94).contains(&q) {
            return Err(user("Invalid read group or reported quality."));
        }
        let event = keys[keys.len() - 1] as usize;
        let target = if table == 1 {
            self.0.get3Keys(group as usize, q as usize, event)
        } else {
            self.0.get4Keys(table - 2, group as usize, q as usize, keys[2], event)
        };
        increment_or_create(target, qual, error).map_err(Failure::from)
    }
}

// Main catches a local UserException directly. Spark reports the same
// exception as the cause of a worker failure, with a different exit status.
pub(crate) enum Execution {
    ReadWalker,
    SparkWorker,
}
impl Execution {
    fn userException(&self, class: &str, message: impl std::fmt::Display) -> Failure {
        match self {
            Self::ReadWalker => user(message),
            Self::SparkWorker => exception(class, message),
        }
    }
}
pub(crate) struct BaseRecalibrationEngine<'a> {
    execution: Execution,
    baq: Option<crate::baq::BAQ>,
    args: &'a RecalibrationArgumentCollection,
    covariates: StandardCovariateList<String>,
    keyCache: CovariateKeyCache<Matrix>,
    tables: Tables,
    skip: Vec<bool>,
    errors: [Vec<f64>; 3],
    defaultQualities: Vec<u8>,
}
impl<'a> BaseRecalibrationEngine<'a> {
    pub(crate) fn new(
        args: &'a RecalibrationArgumentCollection,
        header: &SAMFileHeader,
        execution: Execution,
    ) -> HtsResult<Self> {
        let groups = header.getReadGroups();
        if groups.is_empty() {
            return Err(user("Number of read groups must be >= 1, but is 0"));
        }
        let context = |key: &str, n: i32| {
            ContextSize::new(n).ok_or_else(||Failure(1,if n>13{
            format!("Argument {key} has a bad value: context size cannot be bigger than 13, but was {n}")
        }else{format!("Context size must be positive. Mismatches: {} Indels: {}",args.MISMATCHES_CONTEXT_SIZE,args.INDELS_CONTEXT_SIZE)}))
        };
        let covariates = StandardCovariateList {
            read_group: ReadGroupCovariate::new(groups.iter().map(|rg| {
                rg.getPlatformUnit()
                    .or_else(|| rg.getId())
                    .unwrap_or_default()
                    .to_owned()
            })),
            context: ContextCovariate::new(
                context("mismatches_context_size", args.MISMATCHES_CONTEXT_SIZE)?,
                context("indels_context_size", args.INDELS_CONTEXT_SIZE)?,
            ),
            cycle: CycleCovariate {
                maximum_cycle_value: args.MAXIMUM_CYCLE_VALUE,
            },
        };
        Ok(Self {
            args,
            execution,
            baq: args.enableBAQ.then(|| crate::baq::BAQ::new(args.BAQGOP)),
            covariates,
            keyCache: CovariateKeyCache::default(),
            tables: Tables(NestedIntegerArray::new(groups.len())),
            skip: Vec::new(),
            errors: Default::default(),
            defaultQualities: Vec::new(),
        })
    }

    fn makeReadTransform(&self, read: &mut Cow<'_, SAMRecord>) -> HtsResult<()> {
        let cigar = read.getCigar().map_err(sam_error)?;
        let source = cigar.getCigarElements();
        if source.len() != 1
            || source[0].getLength() == 0
            || source[0].getOperator() != CigarOperator::M
        {
            let mut builder = CigarBuilder::new(true);
            for e in iterElements(cigar) {
                builder.add(e)?;
            }
            let normalized = converted(builder.make())?;
            read.to_mut().setCigar(normalized);
        }
        let n = read.getReadLength() as usize;
        if self.args.defaultBaseQualities >= 0
            && read.getBaseQualities().is_none_or(|q| q.len() < n)
        {
            read.to_mut().setBaseQualities(vec![self.args.defaultBaseQualities as u8; n]);
        }
        if self.args.useOriginalBaseQualities {
            if let Some(qualities) = getOriginalBaseQualities(read)? {
                read.to_mut().setBaseQualities(qualities);
            }
        }
        if let Some(clip) = ReadClipper::adaptorClip(read)? {
            clip.applyHardClipBases(read.to_mut())?;
        }
        // Only a single non-empty M operation bypassed normalization.
        // A still-borrowed read therefore cannot contain a soft clip.
        if let Cow::Owned(changed) = read {
            ReadClipper::hardClipSoftClippedBases(changed)?;
        }
        Ok(())
    }
    fn calculateIsSNPOrIndel(
        &mut self,
        read: &SAMRecord,
        bases: &[u8],
        reference: &mut ReferenceContext,
        end: i32,
    ) -> HtsResult<()> {
        let start = read.getAlignmentStart();
        let refBases = reference.getWindowBases(read.getReferenceName(), start, end)?;
        let reverse = read.getReadNegativeStrandFlag();
        for e in &mut self.errors {
            e.clear();
            e.resize(bases.len(), 0.);
        }
        let mut i = 0;
        let mut j = 0;
        for e in read.getCigar().map_err(sam_error)?.getCigarElements() {
            let n = e.getLength() as usize;
            match e.getOperator().enumToCharacter() {
                b'M' | b'=' | b'X' => {
                    let aligned = bases.get(i..i + n).ok_or("CIGAR beyond read")?;
                    let target = refBases.get(j..j + n).ok_or("CIGAR beyond reference")?;
                    for (k, (&base, &r)) in aligned.iter().zip(target).enumerate() {
                        self.errors[0][i + k] = f64::from(!basesAreEqual(base, r));
                    }
                    i += n;
                    j += n;
                }
                b'D' | b'I' => {
                    let deletion = e.getOperator() == CigarOperator::D;
                    if reverse && !deletion {
                        i += n;
                    }
                    let index = if reverse { Some(i) } else { i.checked_sub(1) };
                    if let Some(p) = index.filter(|&x| x < bases.len()) {
                        self.errors[if deletion { 2 } else { 1 }][p] = 1.;
                    }
                    if deletion {
                        j += n;
                    } else if !reverse {
                        i += n;
                    }
                }
                b'S' => i += n,
                b'N' => j += n,
                b'H' | b'P' => (),
                _ => return Err(user("Unknown CIGAR operator.")),
            }
        }
        Ok(())
    }
    fn calculateSkipArray(
        &mut self,
        read: &SAMRecord,
        bases: &[u8],
        quals: &[u8],
        sites: &[(i32, i32)],
        end: i32,
    ) -> HtsResult<()> {
        self.skip.clear();
        self.skip.extend(bases.iter().zip(quals).map(|(&b, &q)| {
            !isRegularBase(b) || i32::from(q as i8) < self.args.PRESERVE_QSCORES_LESS_THAN
        }));
        if sites.is_empty() {
            return Ok(());
        }
        let length = bases.len() as i32;
        let start = read.getAlignmentStart();
        let cigar = read.getCigar().map_err(sam_error)?;
        for &(a, b) in sites {
            if b < start || a > end {
                continue;
            }
            let index = |v| getReadIndexForReferenceCoordinate(start, cigar, v);
            let first = index(a);
            let last = if a == b { first } else { index(b) };
            // Deletions shift only the inclusive start, even at a single site.
            let left = first.map_or(0, |(i, op)| i - i32::from(op == CigarOperator::D));
            let right = last.map_or(length, |(i, _)| i + 1);
            if left < right && left < length {
                self.skip[left.max(0) as usize..right.min(length) as usize].fill(true);
            }
        }
        Ok(())
    }
    fn calculateAndStoreErrorsInBlock(
        i: usize,
        blockStartIndex: usize,
        errors: &[f64],
        fractionalErrors: &mut [f64],
    ) {
        let start = blockStartIndex.saturating_sub(1);
        let total = errors[start..=i]
            .iter()
            .fold(0_i32, |sum, &e| sum + e as i32);
        fractionalErrors[start..=i].fill(f64::from(total) / (i - start + 1) as f64);
    }
    fn calculateFractionalErrorArray(errors: &mut [f64], baqArray: &[u8]) -> HtsResult<()> {
        if errors.len() != baqArray.len() {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Array length mismatch detected. Malformed read?",
            ));
        }
        let Some(first) = baqArray.iter().position(|&b| b != b'@') else {
            return Ok(());
        };
        // Two consecutive uncertainty blocks can share a flanking base.
        // Preserve its original error count when filling the second block.
        let original = errors.to_vec();
        let mut start = Some(first);
        for (i, &base) in baqArray.iter().enumerate().skip(first + 1) {
            if base == b'@' {
                if let Some(s) = start.take() {
                    Self::calculateAndStoreErrorsInBlock(i, s, &original, errors);
                }
            } else if start.is_none() {
                start = Some(i);
            }
        }
        if let Some(s) = start {
            Self::calculateAndStoreErrorsInBlock(errors.len() - 1, s, &original, errors);
        }
        Ok(())
    }
    pub(crate) fn processRead(
        &mut self,
        read: SAMRecord,
        reference: &mut ReferenceContext,
        known: &[(i32, i32)],
    ) -> HtsResult<()> {
        self.processRecord(Cow::Owned(read), reference, known)
    }

    /// ReadsPipelineSpark reuses the untransformed record when applying
    /// the report. Detach once, at the first mutation of its training copy.
    pub(crate) fn processBorrowedRead(
        &mut self,
        read: &SAMRecord,
        reference: &mut ReferenceContext,
        known: &[(i32, i32)],
    ) -> HtsResult<()> {
        self.processRecord(Cow::Borrowed(read), reference, known)
    }

    fn processRecord(
        &mut self,
        mut read: Cow<'_, SAMRecord>,
        reference: &mut ReferenceContext,
        known: &[(i32, i32)],
    ) -> HtsResult<()> {
        self.makeReadTransform(&mut read)?;
        let read: &SAMRecord = read.as_ref();
        let length = read.getReadLength();
        if length == 0 {
            return Ok(());
        }
        let rg = read
            .getReadGroup()
            .map_err(sam_error)?
            .ok_or("Missing read group.")?;
        if rg.getPlatform().is_none()
            && self.args.DEFAULT_PLATFORM.is_none()
            && self.args.FORCE_PLATFORM.is_none()
        {
            let name = read.getReadName().unwrap_or_default();
            return Err(self.execution.userException("org.broadinstitute.hellbender.exceptions.UserException$MalformedRead",format!(
              "Read {name} {}:{}-{} is malformed: The input .bam file contains reads with no platform information. First observed at read with name = {name}",
              read.getReferenceName(),read.getAlignmentStart(),read.getAlignmentEnd().map_err(sam_error)?)));
        }
        let bases = read.getReadBases().unwrap_or_default();
        let quals = read.getBaseQualities().unwrap_or_default();
        if quals.len() != bases.len() {
            return Err(user("Missing or incomplete base quality array."));
        }
        // This is the transformed interval. No further clipping occurs before
        // the known-site mask, so reuse the same CIGAR-derived end position.
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        self.calculateIsSNPOrIndel(read, bases, reference, end)?;
        if let Some(baq) = self.baq.as_mut() {
            if self.errors.iter().flatten().any(|&e| e != 0.0) {
                let Some(tag) = baq.baqRead(read, reference)? else {
                    return Ok(());
                };
                for errors in &mut self.errors {
                    Self::calculateFractionalErrorArray(errors, tag)?;
                }
            }
        }
        self.calculateSkipArray(read, bases, quals, known, end)?;
        let indel = |tag: &str| -> HtsResult<Option<Vec<u8>>> {
            let value = read.getStringAttribute(tag).map_err(user)?;
            match value {
                Some(text) => SAMUtils::fastqToPhred(text).map_err(user),
                None => Ok(None),
            }
        };
        let ins = indel("BI")?;
        let del = indel("BD")?;
        self.defaultQualities.resize(length as usize, 45);
        let mut data = Read {
            group: rg
                .getPlatformUnit()
                .or_else(|| rg.getId())
                .unwrap_or_default(),
            bases,
            quals,
            ins: ins.as_deref().unwrap_or(&self.defaultQualities),
            del: del.as_deref().unwrap_or(&self.defaultQualities),
            reverse: read.getReadNegativeStrandFlag(),
            second: read.getReadPairedFlag() && read.getFlags() & 128 != 0,
            tail: self.args.LOW_QUAL_TAIL,
        };
        let matrix = computeCovariates(
            &mut data,
            &self.covariates,
            true,
            Some(&mut self.keyCache),
            &mut Storage,
        )
        .map_err(|error| match error {
            CovariateError::Matrix(e) => Failure::from(e),
            CovariateError::Cycle(e) => self
                .execution
                .userException("org.broadinstitute.hellbender.exceptions.UserException", e),
        })?;
        let info = ReadRecalibrationInfo {
            skips: &self.skip,
            baseQuals: quals,
            insertionQuals: ins.as_deref(),
            deletionQuals: del.as_deref(),
            errors: [&self.errors[0], &self.errors[1], &self.errors[2]],
        };
        let mut updates = super::BaseRecalibrationEngine {
            finalized: false,
            recalTables: &mut self.tables,
            nCovariates: 4,
            cachedEventTypes: if self.args.computeIndelBQSRTables {
                &[BASE_SUBSTITUTION, BASE_INSERTION, BASE_DELETION]
            } else {
                &[BASE_SUBSTITUTION]
            },
        };
        updates.updateRecalTablesForRead(length, &info, &matrix, &mut Storage)
    }
    pub(crate) fn takeTables(&mut self) -> Tables {
        let empty = Tables(NestedIntegerArray::new(self.tables.0.getDimensions()[0]));
        std::mem::replace(&mut self.tables, empty)
    }
    pub(crate) fn setTables(&mut self, tables: Tables) {
        self.tables = tables;
    }
    pub(crate) fn finalizeData(self) -> HtsResult<GATKReport> {
        let mut tables: [ReportTable; 3] = Default::default();
        let context = &self.covariates.context;
        let cycle = &self.covariates.cycle;
        let contextName = <ContextCovariate as Covariate>::parseNameForReport();
        let cycleName = <CycleCovariate as Covariate>::parseNameForReport();
        for (i, row) in self.tables.0.rows().enumerate() {
            let Some(score) = row.score else { continue };
            let event = ['M', 'I', 'D'][i % 3];
            let q = (i / 3 % 94) as u8;
            let group = Covariate::formatKey(&self.covariates.read_group, (i / (94 * 3)) as i32)
                .map_err(user)?;
            let key = |quality: u8, covariateValue: String, covariateName: &str| ReportKey {
                readGroup: group.encode_utf16().collect(),
                quality,
                covariateValue,
                covariateName: covariateName.to_owned(),
                event,
            };
            // collapseQualityScoreTableToReadGroupTable visits qualities
            // in ascending numeric order for each (group, event) pair.
            tables[0]
                .entry(key(0, String::new(), ""))
                .and_modify(|d| d.combine(&score))
                .or_insert(score);
            tables[1].insert(key(q, String::new(), ""), score);
            let [contexts, cycles] = row.optional;
            for (v, d) in contexts.getAllLeaves() {
                let value = Covariate::<String>::formatKey(context, v)
                    .map_err(user)?
                    .ok_or_else(|| user("Missing context in recalibration table."))?;
                tables[2].insert(key(q, value, contextName), d);
            }
            for (v, d) in cycles.getAllLeaves() {
                let value = Covariate::<String>::formatKey(cycle, v);
                tables[2].insert(key(q, value, cycleName), d);
            }
        }
        if self.baq.is_some() {
            // RecalUtils.NUMBER_ERRORS_DECIMAL_PLACES is 2. Round only
            // after collapseQualityScoreTableToReadGroupTable has completed.
            for datum in tables.iter_mut().flat_map(|table| table.values_mut()) {
                let n = datum.getNumMismatches();
                let ulp = f64::from_bits(n.to_bits() + 1) - n;
                datum.setNumMismatches(
                    rupicard_jdk::java::lang::math::round_f64((n + ulp) * 100.) as f64 / 100.,
                )?;
            }
        }
        // A partition merge also recalculates reported quality at the
        // leaves. A direct per-quality count is already integral.
        let rounded = if self.baq.is_some() { 3 } else { 1 };
        for datum in tables[..rounded].iter_mut().flat_map(|t| t.values_mut()) {
            let q = datum.reportedQuality;
            let magnitude = q.abs();
            let ulp = f64::from_bits(magnitude.to_bits() + 1) - magnitude;
            datum.reportedQuality =
                rupicard_jdk::java::lang::math::round_f64((q + ulp) * 10_000.) as f64 / 10_000.;
        }
        if self.args.QUANTIZING_LEVELS <= 0 {
            return Err(exception(
                "java.lang.NullPointerException",
                "Cannot read field \"subIntervals\" because \"minMerge\" is null",
            ));
        }
        let quantized = QuantizationInfo::new(&mut tables[1], self.args.QUANTIZING_LEVELS as usize);
        Ok(GATKReport::fromTables(
            [
                self.args.generateReportTable(),
                quantized.generateReportTable(),
            ]
            .into_iter()
            .chain(generateReportTables(tables)),
        ))
    }
}
