use super::{
    converter::Segment,
    genes::GeneListOutputRenderer,
    simple::{SimpleTsvOutputRenderer, COLUMNS},
    user, HtsResult,
};
use std::path::{Path, PathBuf};

pub(super) struct CompositeOutputRenderer<'a> {
    output: SimpleTsvOutputRenderer,
    genes: GeneListOutputRenderer,
    gene_path: PathBuf,
    exclude: &'a [&'a str],
    annotations: super::simple::Annotations,
}
impl<'a> CompositeOutputRenderer<'a> {
    pub fn new(
        path: &str,
        exclude: &'a [&'a str],
        annotations: super::simple::Annotations,
    ) -> HtsResult<Self> {
        Ok(Self {
            output: SimpleTsvOutputRenderer::new(
                Path::new(path),
                &COLUMNS,
                exclude,
                &annotations,
                false,
            )?,
            annotations,
            genes: GeneListOutputRenderer::default(),
            gene_path: format!("{path}.gene_list.txt").into(),
            exclude,
        })
    }
    pub fn write(&mut self, seg: &Segment<'_>, annotation: Option<[String; 5]>) -> HtsResult<()> {
        let symbolic = annotation.is_some();
        let [genes, left, right, start_exon, end_exon] = annotation.unwrap_or_else(|| {
            std::array::from_fn(|_| super::shared::UNKNOWN_VALUE_STRING.to_owned())
        });
        let location = super::locatable::create(seg.record);
        let field = |name: &str| seg.field(name);
        let allele = if symbolic {
            ""
        } else {
            super::shared::UNKNOWN_VALUE_STRING
        };
        let row: [&str; 15] = [
            allele,
            &right,
            &location.end,
            &left,
            field("Segment_Mean"),
            &genes,
            field("Sample"),
            &location.start,
            location.contig,
            field("build"),
            field("Num_Probes"),
            &start_exon,
            &end_exon,
            allele,
            field("Segment_Call"),
        ];
        self.output.write(&row)?;
        if !symbolic {
            return Err(user(format!("Bad input: Is the input a file of segment variant contexts?  Variant context does not represent a copy number segment: {}",seg.diagnostic())));
        }
        self.genes.write(&row);
        Ok(())
    }
    pub fn close(self) -> HtsResult<()> {
        self.output.close()?;
        self.genes
            .flushAllGenes(&self.gene_path, self.exclude, &self.annotations)
    }
}
