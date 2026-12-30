//! Header additions from the pinned GATK4.7 FilterMutectCalls registry.
use crate::{failure::HtsResult,variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeader,VCFHeaderLine,VCFMetadataLine,VCFFilterHeaderLine,VCFInfoHeaderLine,VCFHeaderLineCount,VCFHeaderLineType};
pub(super) fn outputHeader(input:&VCFHeader,command:Vec<VCFMetadataLine>)->HtsResult<VCFHeader>{
 let mut lines=input.getMetaDataInSortedOrder().map_err(internal)?;
 lines.retain(|line|line.getKey()!="filtering_status");
 lines.push(VCFHeaderLine::new("filtering_status","These calls have been filtered by FilterMutectCalls to label false positives with a list of failed filters and true positives with PASS.").map_err(internal)?.into());
 lines.push(VCFInfoHeaderLine::new("STRQ",1,VCFHeaderLineType::Integer,"Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors").map_err(internal)?.into());
 for(name,description)in [
  ("PASS","Site contains at least one allele that passes filters"),
  ("slippage","Site filtered due to contraction of short tandem repeat region"),
  ("panel_of_normals","Blacklisted site in panel of normals"),
  ("clustered_events","Clustered events observed in the tumor"),
  ("weak_evidence","Mutation does not meet likelihood threshold"),
  ("germline","Evidence indicates this site is germline, not somatic"),
  ("multiallelic","Site filtered because too many alt alleles pass tumor LOD"),
  ("strand_bias","Evidence for alt allele comes from one read direction only"),
  ("normal_artifact","artifact_in_normal"),
  ("base_qual","alt median base quality"),
  ("map_qual","ref - alt median mapping quality"),
  ("fragment","abs(ref - alt) median fragment length"),
  ("position","median distance of alt variants from end of reads"),
  ("contamination","contamination"),
  ("duplicate","evidence for alt allele is overrepresented by apparent duplicates"),
  ("orientation","orientation bias detected by the orientation bias mixture model"),
  ("haplotype","Variant near filtered variant on same haplotype."),
  ("strict_strand","Evidence for alt allele is not represented in both directions"),
  ("n_ratio","Ratio of N to alt exceeds specified ratio"),
  ("low_allele_frac","Allele fraction is below specified threshold"),
  ("possible_numt","Allele depth is below expected coverage of NuMT in autosome"),
  ("FAIL","Fail the site if all alleles fail but for different reasons."),
 ]{lines.push(VCFFilterHeaderLine::new(name,description).map_err(internal)?.into());}
 lines.push(VCFInfoHeaderLine::new("AS_FilterStatus",VCFHeaderLineCount::A,VCFHeaderLineType::String,"Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles.").map_err(internal)?.into());
 lines.extend(command);
 VCFHeader::fromMetaDataAndSamples(lines,input.getGenotypeSamples().to_vec()).map_err(internal)
}
