//! Creation and lazy read access to version 7 GATK read-count panels.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hdf5_file::{HDF5File, Writer},
    hdf5_utils::{self, NUMBER_OF_ROWS_SUB_PATH},
    simple_interval::SimpleInterval,
    svd_denoising_utils::{preprocessAndStandardizePanel, PanelPreprocessing},
    svd_read_count_panel_of_normals::SVDReadCountPanelOfNormals,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{
    util::BufferedLineReader, SAMFileHeader, SAMSequenceDictionary, SAMTextHeaderCodec,
};
use std::{
    cell::OnceCell,
    path::{Path, PathBuf},
};

const CURRENT_PON_VERSION: f64 = 7.0;
const VERSION_PATH: &str = "/version/value";
const COMMAND_LINE_PATH: &str = "/command_line/value";
const ORIGINAL_SAMPLE_FILENAMES_PATH: &str = "/original_data/sample_filenames";
const PANEL_SAMPLE_FILENAMES_PATH: &str = "/panel/sample_filenames";
const SEQUENCE_DICTIONARY_PATH: &str = "/sequence_dictionary/value";
const ORIGINAL_READ_COUNTS_PATH: &str = "/original_data/read_counts_samples_by_intervals";
const ORIGINAL_INTERVALS_PATH: &str = "/original_data/intervals";
const ORIGINAL_INTERVAL_GC_CONTENT_PATH: &str = "/original_data/interval_gc_content";
const PANEL_INTERVALS_PATH: &str = "/panel/intervals";
const PANEL_INTERVAL_FRACTIONAL_MEDIANS_PATH: &str = "/panel/interval_fractional_medians";
const PANEL_SINGULAR_VALUES_PATH: &str = "/panel/singular_values";
const PANEL_EIGENSAMPLE_VECTORS_PATH: &str = "/panel/transposed_eigensamples_samples_by_intervals";

pub struct HDF5SVDReadCountPanelOfNormals {
    file: HDF5File,
    filename: PathBuf,
    sequenceDictionary: OnceCell<SAMSequenceDictionary>,
    originalIntervals: OnceCell<Vec<SimpleInterval>>,
    panelIntervals: OnceCell<Vec<SimpleInterval>>,
}

fn lazy<T>(cell: &OnceCell<T>, read: impl FnOnce() -> HtsResult<T>) -> HtsResult<&T> {
    if let Some(value) = cell.get() {
        return Ok(value);
    }
    let loaded = read()?;
    Ok(cell.get_or_init(|| loaded))
}

impl HDF5SVDReadCountPanelOfNormals {
    #[allow(clippy::too_many_arguments)]
    pub fn create(
        outFile: &Path,
        commandLine: &str,
        sequenceDictionary: &SAMSequenceDictionary,
        originalReadCounts: &mut [Vec<f64>],
        originalSampleFilenames: &[String],
        originalIntervals: &[&SimpleInterval],
        intervalGCContent: Option<&[f64]>,
        params: &PanelPreprocessing,
        numEigensamplesRequested: usize,
        maximumChunkSize: usize,
    ) -> HtsResult<()> {
        let mut file = Writer::new();
        file.makeDoubleArray(VERSION_PATH, &[CURRENT_PON_VERSION])
            .map_err(user)?;
        file.makeStringArray(COMMAND_LINE_PATH, &[commandLine])
            .map_err(user)?;
        let header =
            SAMFileHeader::withSequenceDictionary(sequenceDictionary.clone()).getSAMString();
        file.makeStringArray(SEQUENCE_DICTIONARY_PATH, &[&header])
            .map_err(user)?;
        // Preserve the unmodified counts before GATK's in-place preprocessing.
        hdf5_utils::writeChunkedDoubleMatrix(
            &mut file,
            ORIGINAL_READ_COUNTS_PATH,
            originalReadCounts,
            maximumChunkSize,
        )?;
        let names = originalSampleFilenames
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        file.makeStringArray(ORIGINAL_SAMPLE_FILENAMES_PATH, &names)
            .map_err(user)?;
        hdf5_utils::writeSimpleIntervals(
            &mut file,
            ORIGINAL_INTERVALS_PATH,
            originalIntervals.iter().copied(),
        )?;
        if let Some(gc) = intervalGCContent {
            file.makeDoubleArray(ORIGINAL_INTERVAL_GC_CONTENT_PATH, gc)
                .map_err(user)?;
        }
        let result = preprocessAndStandardizePanel(originalReadCounts, intervalGCContent, params)
            .map_err(creationFailure)?;
        let panelSampleFilenames = names
            .into_iter()
            .zip(&result.filterSamples)
            .filter_map(|(name, &skip)| (!skip).then_some(name))
            .collect::<Vec<_>>();
        let panelIntervals = originalIntervals
            .iter()
            .zip(&result.filterIntervals)
            .filter_map(|(&interval, &skip)| (!skip).then_some(interval))
            .collect::<Vec<_>>();
        file.makeStringArray(PANEL_SAMPLE_FILENAMES_PATH, &panelSampleFilenames)
            .map_err(user)?;
        hdf5_utils::writeSimpleIntervals(
            &mut file,
            PANEL_INTERVALS_PATH,
            // writeSimpleIntervals clones its iterator for each output field.
            // Borrow the references so those clones do not duplicate the vector.
            panelIntervals.iter().copied(),
        )?;
        drop(panelIntervals);
        file.makeDoubleArray(
            PANEL_INTERVAL_FRACTIONAL_MEDIANS_PATH,
            &result.panelIntervalFractionalMedians,
        )
        .map_err(user)?;
        let numPanelSamples = result.preprocessedStandardizedValues.len();
        if numPanelSamples > 1 && numEigensamplesRequested > 0 {
            #[cfg(not(feature = "jvm-free"))]
            return Err(Failure(
                69,
                "Nonzero-rank panels require the Spark-compatible SVD.".into(),
            ));
            #[cfg(feature = "jvm-free")]
            Self::writeEigensamples(
                &mut file,
                result.preprocessedStandardizedValues,
                numEigensamplesRequested,
                maximumChunkSize,
            )?;
        }
        file.closePanel(outFile).map_err(|err| creationFailure(user(err)))
    }

    #[cfg(feature = "jvm-free")]
    fn writeEigensamples(
        file: &mut Writer,
        mut values: Vec<Vec<f64>>,
        numEigensamplesRequested: usize,
        maximumChunkSize: usize,
    ) -> HtsResult<()> {
        use crate::{
            command_line_program_native::warnEnabled,
            spark_converter::{SparkConverter, SparkFactors},
            spark_row_matrix::LocalSparkContext,
        };
        const NUM_SLICES_FOR_SPARK_MATRIX_CONVERSION: usize = 100;
        const EPSILON: f64 = 1.0e-9;
        let unsupported = || Failure(
            69,
            "Nonzero-rank panels require the Spark-compatible SVD.".into(),
        );
        let numPanelSamples = values.len();
        let numPanelIntervals = values.first().map_or(0, Vec::len);
        let numEigensamples = numEigensamplesRequested.min(numPanelSamples);
        // Reject unsupported solvers before allocating the transposed matrix.
        // LocalSparkContext also checks its own MLlib strategy at computeSVD.
        if numPanelSamples > rupicard_lapack::SMLSIZ
            || numEigensamples < numPanelSamples / 3
            || numPanelIntervals == 0
            || values.iter().any(|row| row.len() != numPanelIntervals)
        {
            return Err(unsupported());
        }
        let cachedRows = i32::try_from(numPanelIntervals).map_err(|_| unsupported())?;
        if numEigensamples < numEigensamplesRequested && warnEnabled() {
            eprintln!("WARN  HDF5SVDReadCountPanelOfNormals - {numEigensamplesRequested} eigensamples were requested but only {numEigensamples} are available in the panel of normals...");
        }
        let SparkFactors { U, s, .. } = {
            // Spark receives one row per interval, with retained samples in input order.
            let mut rows = Vec::with_capacity(numPanelIntervals);
            for i in 0..numPanelIntervals {
                let mut row = Vec::with_capacity(numPanelSamples);
                for sample in &values {
                    let x = sample[i];
                    if !x.is_finite() {
                        return Err(unsupported());
                    }
                    row.push(x);
                }
                rows.push(row);
            }
            let context = LocalSparkContext;
            let matrix = SparkConverter::convertRealMatrixToSparkRowMatrix(
                &context,
                &rows,
                NUM_SLICES_FOR_SPARK_MATRIX_CONVERSION,
            )?;
            matrix.computeSVD(numEigensamples, true, EPSILON)
                .map_err(|error| if error.0 == 69 { error } else { creationFailure(error) })?
        };
        let rank = s.len();
        if rank > numEigensamples || s.iter().any(|&x| !x.is_finite() || x < 0.0) {
            return Err(unsupported());
        }
        if !s.iter().any(|&x| x > EPSILON) {
            return Err(creationFailure(user("org.broadinstitute.hellbender.exceptions.UserException: No non-zero singular values were found.  It may be necessary to use stricter parameters for filtering.  For example, use a larger value of minimum-interval-median-percentile.")));
        }
        if rank < numEigensamples && warnEnabled() {
            eprintln!("WARN  HDF5SVDReadCountPanelOfNormals - Attempted to truncate at {numEigensamples} eigensamples, but only {rank} non-zero singular values were found...");
        }
        if U.len() != numPanelIntervals || U.first().map(Vec::len) != Some(rank) {
            return Err(unsupported());
        }
        let vectors = SparkConverter::convertSparkRowMatrixToRealMatrix(Some(U), cachedRows)?;
        // writeEigensampleVectors stores U transposed. The retained rank cannot
        // exceed the sample count, so reuse the standardized rows as storage.
        values.truncate(rank);
        for (i, row) in vectors.into_iter().enumerate() {
            for (dest, x) in values.iter_mut().zip(row) {
                if !x.is_finite() {
                    return Err(unsupported());
                }
                dest[i] = x;
            }
        }
        file.makeDoubleArray(PANEL_SINGULAR_VALUES_PATH, &s).map_err(user)?;
        hdf5_utils::writeChunkedDoubleMatrix(
            file,
            PANEL_EIGENSAMPLE_VECTORS_PATH,
            &values,
            maximumChunkSize,
        )
    }

    pub fn read(filename: &Path) -> HtsResult<Self> {
        let file = HDF5File::open(filename).map_err(|error| {
            let reason = match error.kind() {
                std::io::ErrorKind::InvalidInput => "Not an HDF5 file",
                std::io::ErrorKind::InvalidData => return Failure(69,error.to_string()),
                _ => "Unable to open file",
            };
            let full = std::path::absolute(filename).unwrap_or_else(|_|filename.to_path_buf());
            Failure(3,format!("org.broadinstitute.hdf5.HDF5LibException: exception when opening '{}' with READ_ONLY mode: {reason}",full.display()))
        })?;
        let panel = Self {
            file,
            filename: filename.to_owned(),
            sequenceDictionary: OnceCell::new(),
            originalIntervals: OnceCell::new(),
            panelIntervals: OnceCell::new(),
        };
        let version = panel.getVersion()?;
        if version < CURRENT_PON_VERSION {
            return Err(user(format!("Bad input: The version of the specified panel of normals ({version:.6}) is older than the current version ({CURRENT_PON_VERSION:.6}).")));
        }
        Ok(panel)
    }
}

fn creationFailure(error: Failure) -> Failure {
    let reason = if error.0 == 2 && error.1.starts_with("Bad input:") {
        format!(
            "org.broadinstitute.hellbender.exceptions.UserException$BadInput: {}",
            error.1
        )
    } else {
        error.1
    };
    Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Could not create panel of normals.  It may be necessary to use stricter parameters for filtering.  For example, use a larger value of minimum-interval-median-percentile.\nCaused by: {reason}"))
}

impl SVDReadCountPanelOfNormals for HDF5SVDReadCountPanelOfNormals {
    fn getVersion(&self) -> HtsResult<f64> {
        if !self.file.isPresent(VERSION_PATH).map_err(user)? {
            return Err(user(format!("Bad input: The panel of normals is out of date and incompatible.  Please use a panel of normals that was created by CreateReadCountPanelOfNormals and is version {CURRENT_PON_VERSION:.1}.")));
        }
        self.file.readDouble(VERSION_PATH).map_err(user)
    }

    fn getNumEigensamples(&self) -> HtsResult<usize> {
        let path = format!("{PANEL_EIGENSAMPLE_VECTORS_PATH}{NUMBER_OF_ROWS_SUB_PATH}");
        // GATK omits the eigensample group for a single retained sample or
        // an explicitly zero requested rank. Distinguish absence from corruption.
        if !self.file.isPresent(&path).map_err(user)? {
            return Ok(0);
        }
        let rows = self.file.readDouble(&path).map_err(user)?;
        if !(0.0..=f64::from(i32::MAX)).contains(&rows) || rows.fract() != 0.0 {
            return Err(user("Invalid number of eigensamples in panel."));
        }
        Ok(rows as usize)
    }

    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        lazy(&self.sequenceDictionary, || {
            let headers = self
                .file
                .readStringArray(SEQUENCE_DICTIONARY_PATH)
                .map_err(user)?;
            let header = headers
                .first()
                .ok_or_else(|| user("Missing HDF5 sequence dictionary"))?;
            let mut reader = BufferedLineReader::fromString(header);
            let decoded = SAMTextHeaderCodec::new()
                .decode(&mut reader, self.filename.to_str())
                .map_err(user)?;
            Ok(decoded.getSequenceDictionary().clone())
        })
    }

    fn getOriginalReadCounts(&self) -> HtsResult<Vec<Vec<f64>>> {
        hdf5_utils::readChunkedDoubleMatrix(&self.file, &self.filename, ORIGINAL_READ_COUNTS_PATH)
    }

    fn getOriginalIntervals(&self) -> HtsResult<&[SimpleInterval]> {
        Ok(lazy(&self.originalIntervals, || {
            hdf5_utils::readIntervals(&self.file, ORIGINAL_INTERVALS_PATH)
        })?)
    }

    fn getOriginalIntervalGCContent(&self) -> HtsResult<Option<Vec<f64>>> {
        if !self
            .file
            .isPresent(ORIGINAL_INTERVAL_GC_CONTENT_PATH)
            .map_err(user)?
        {
            return Ok(None);
        }
        self.file
            .readDoubleArray(ORIGINAL_INTERVAL_GC_CONTENT_PATH)
            .map(Some)
            .map_err(user)
    }

    fn getPanelIntervals(&self) -> HtsResult<&[SimpleInterval]> {
        Ok(lazy(&self.panelIntervals, || {
            hdf5_utils::readIntervals(&self.file, PANEL_INTERVALS_PATH)
        })?)
    }

    fn getPanelIntervalFractionalMedians(&self) -> HtsResult<Vec<f64>> {
        self.file
            .readDoubleArray(PANEL_INTERVAL_FRACTIONAL_MEDIANS_PATH)
            .map_err(user)
    }

    fn getSingularValues(&self) -> HtsResult<Vec<f64>> {
        if self.getNumEigensamples()? == 0 {
            return Err(Failure(3,"java.lang.UnsupportedOperationException: No singular values were available.  This is because the panel only contains a single sample or no eigensamples were requested upon panel creation.".into()));
        }
        self.file
            .readDoubleArray(PANEL_SINGULAR_VALUES_PATH)
            .map_err(user)
    }

    fn getEigensampleVectors(&self) -> HtsResult<Vec<Vec<f64>>> {
        if self.getNumEigensamples()? == 0 {
            return Err(Failure(3,"java.lang.UnsupportedOperationException: No eigensample vectors were available.  This is because the panel only contains a single sample or no eigensamples were requested upon panel creation.".into()));
        }
        let transposed = hdf5_utils::readChunkedDoubleMatrix(
            &self.file,
            &self.filename,
            PANEL_EIGENSAMPLE_VECTORS_PATH,
        )?;
        let first = transposed
            .first()
            .ok_or_else(|| user("Missing eigensample vectors."))?;
        Ok((0..first.len())
            .map(|i| transposed.iter().map(|row| row[i]).collect())
            .collect())
    }
}
