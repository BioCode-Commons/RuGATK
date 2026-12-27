//! Funcotator metadata precedence: Mutect header lines, one sample,
//! then the case-sensitive list of conventional tumor and normal names.
use super::tn_pair::TumorNormalPair;
use ruhtsjdk::htsjdk::variant::vcf::VCFHeader;
const TUMOR_SAMPLE_NAME_LIST: &[&str] = &["TUMOR", "CASE", "MET"];
const NORMAL_SAMPLE_NAME_LIST: &[&str] = &["NORMAL", "CONTROL"];
const NO_NORMAL: &str = "";

pub(super) fn extractPossibleTumorNormalPairs(header: &VCFHeader) -> Vec<TumorNormalPair> {
    if let Some(tumor) = header.getMetaDataLine("tumor_sample") {
        let normal = header
            .getMetaDataLine("normal_sample")
            .and_then(|line| line.getValue())
            .unwrap_or(NO_NORMAL);
        return vec![TumorNormalPair::new(
            tumor.getValue().unwrap_or_default(),
            normal,
        )];
    }
    let samples = header
        .getSampleNamesInOrder()
        .unwrap_or_else(|| header.getGenotypeSamples());
    if let [only] = samples {
        return vec![TumorNormalPair::new(only, NO_NORMAL)];
    }
    let mut pairs = Vec::new();
    for tumor in samples
        .iter()
        .filter(|s| TUMOR_SAMPLE_NAME_LIST.contains(&s.as_str()))
    {
        for normal in samples
            .iter()
            .filter(|s| NORMAL_SAMPLE_NAME_LIST.contains(&s.as_str()))
        {
            pairs.push(TumorNormalPair::new(tumor, normal))
        }
    }
    pairs
}
