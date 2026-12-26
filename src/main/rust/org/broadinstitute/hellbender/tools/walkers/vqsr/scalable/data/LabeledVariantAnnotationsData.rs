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
