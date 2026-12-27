//! HDF5 output for GATK 4.7.0.0 labeled and unlabeled annotation data.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hdf5_file::Writer,
    hdf5_utils as hdf5,
    labeled_variant_annotations_datum::{LabeledVariantAnnotationsDatum as Datum, Metadata},
    variant_walker_base_native::internal,
    vqsr_variant_type::VariantType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use std::path::Path;

pub(crate) struct LabeledVariantAnnotationsData<'a> {
    names: &'a [String],
    labels: &'a [String],
    useASAnnotations: bool,
    // Whole records, not individual alleles, are reservoir slots.
    records: Vec<Vec<Datum>>,
}
impl<'a> LabeledVariantAnnotationsData<'a> {
    pub(crate) fn new(names: &'a [String], labels: &'a [String], useASAnnotations: bool) -> Self {
        Self {
            names,
            labels,
            useASAnnotations,
            records: Vec::new(),
        }
    }
    pub(crate) fn size(&self) -> usize {
        self.records.len()
    }
    pub(crate) fn last(&self) -> &[Datum] {
        self.records.last().expect("record just added").as_slice()
    }
    fn make(&self, vc: &VariantContext, metadata: Vec<Metadata>) -> HtsResult<Vec<Datum>> {
        metadata
            .into_iter()
            .map(|m| Datum::new(vc, m, self.names, self.useASAnnotations))
            .collect()
    }
    pub(crate) fn add(&mut self, vc: &VariantContext, metadata: Vec<Metadata>) -> HtsResult<()> {
        self.records.push(self.make(vc, metadata)?);
        Ok(())
    }
    pub(crate) fn set(
        &mut self,
        index: usize,
        vc: &VariantContext,
        metadata: Vec<Metadata>,
    ) -> HtsResult<()> {
        self.records[index] = self.make(vc, metadata)?;
        Ok(())
    }
    pub(crate) fn writeHDF5(self, path: &Path, omitAlleles: bool) -> HtsResult<()> {
        let mut data = self.records.into_iter().flatten().collect::<Vec<_>>();
        let mut file = Writer::new();
        hdf5::writeSimpleIntervals(&mut file, "/intervals", data.iter().map(|d| &d.interval))?;
        if !omitAlleles {
            let refs = data
                .iter()
                .map(|d| d.refAllele.getDisplayString())
                .collect::<Vec<_>>();
            file.makeStringArray(
                "/alleles/ref",
                &refs.iter().map(|s| s.as_ref()).collect::<Vec<&str>>(),
            )
            .map_err(internal)?;
            let alts = data
                .iter()
                .map(|d| {
                    d.metadata
                        .altAlleles
                        .iter()
                        .map(Allele::getDisplayString)
                        .collect::<Vec<_>>()
                        .join(",")
                })
                .collect::<Vec<_>>();
            file.makeStringArray(
                "/alleles/alt",
                &alts.iter().map(String::as_str).collect::<Vec<_>>(),
            )
            .map_err(internal)?;
        }
        file.makeStringArray(
            "/annotations/names",
            &self.names.iter().map(String::as_str).collect::<Vec<_>>(),
        )
        .map_err(internal)?;
        let matrix = data
            .iter_mut()
            .map(|d| std::mem::take(&mut d.annotations))
            .collect::<Vec<_>>();
        hdf5::writeChunkedDoubleMatrix(
            &mut file,
            "/annotations",
            &matrix,
            hdf5::MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX / 16,
        )?;
        drop(matrix);
        let mut flags = data
            .iter()
            .map(|d| f64::from(d.metadata.variantType == VariantType::SNP))
            .collect::<Vec<_>>();
        file.makeDoubleArray("/labels/snp", &flags)
            .map_err(internal)?;
        for label in self.labels {
            for (f, d) in flags.iter_mut().zip(&data) {
                *f = f64::from(d.metadata.labels.contains(label));
            }
            file.makeDoubleArray(&format!("/labels/{label}"), &flags)
                .map_err(internal)?;
        }
        file.close(path).map_err(internal)
    }
}

use crate::{hdf5_file::HDF5File, queryname_sam::exception};
pub(crate) const TRAINING_LABEL: &str = "training";
pub(crate) const CALIBRATION_LABEL: &str = "calibration";
pub(crate) const SNP_LABEL: &str = "snp";
const ANNOTATIONS_NAMES_PATH: &str = "/annotations/names";
const ANNOTATIONS_PATH: &str = "/annotations";

impl LabeledVariantAnnotationsData<'_> {
    pub(crate) fn readAnnotationNames(file: &HDF5File, path: &Path) -> HtsResult<Vec<String>> {
        file.readStringArray(ANNOTATIONS_NAMES_PATH)
            .map(|names| names.into_iter().map(String::from).collect())
            .map_err(|err| {
                exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!(
                        "Exception encountered during reading of annotation names from {}: {err}",
                        path.display()
                    ),
                )
            })
    }
    pub(crate) fn readAnnotations(file: &HDF5File, path: &Path) -> HtsResult<Vec<Vec<f64>>> {
        hdf5::readChunkedDoubleMatrix(file, path, ANNOTATIONS_PATH)
    }
    pub(crate) fn readLabel(file: &HDF5File, path: &Path, label: &str) -> HtsResult<Vec<bool>> {
        let key = format!("/labels/{label}");
        let failed = |msg: &str| {
            exception("org.broadinstitute.hellbender.exceptions.GATKException",
    format!("Exception encountered during reading of label {label} from {0}: org.broadinstitute.hdf5.HDF5LibException: exception when reading from data-set '{key}' in file '{0}': {msg}",path.display()))
        };
        if !file.isPresent(&key).map_err(|e| failed(&e.to_string()))? {
            return Err(failed("Object not found"));
        }
        file.readDoubleArray(&key)
            .map(|xs| xs.into_iter().map(|x| x == 1.).collect())
            .map_err(|e| failed(&e.to_string()))
    }
    pub(crate) fn subsetAnnotationsToTemporaryFile(
        names: &[String],
        annotations: &[Vec<f64>],
        subset: &[bool],
        path: &Path,
    ) -> HtsResult<()> {
        let illegal = |msg: &str| exception("java.lang.IllegalArgumentException", msg);
        if names.is_empty() {
            return Err(illegal("Number of annotation names must be positive."));
        }
        let first = annotations
            .first()
            .ok_or_else(|| illegal("Number of annotation data points must be positive."))?;
        if first.len() != names.len() {
            return Err(illegal(
                "Number of annotation names must match number of features in annotation data.",
            ));
        }
        let rows = subset
            .iter()
            .enumerate()
            .filter(|(_, pass)| **pass)
            .map(|(i, _)| {
                annotations.get(i).cloned().ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {i} out of bounds for length {}", annotations.len()),
                    )
                })
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let mut writer = Writer::new();
        writer
            .makeStringArray(
                ANNOTATIONS_NAMES_PATH,
                &names.iter().map(String::as_str).collect::<Vec<_>>(),
            )
            .map_err(internal)?;
        hdf5::writeChunkedDoubleMatrix(
            &mut writer,
            ANNOTATIONS_PATH,
            &rows,
            hdf5::MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX / 16,
        )?;
        writer.close(path).map_err(internal)
    }
}
