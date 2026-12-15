//! INFO, FORMAT and FILTER header lookup from the GATKVCFHeaderLines registry.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::*, java_stack_trace::Site, numt_diagnostics::native_error,
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::{
    collections::HashMap,
    sync::{Mutex, OnceLock},
};
pub fn getFilterLine<'j>(env: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
    let (key,description)=match name {
        LOW_QUAL_FILTER_NAME=>(LOW_QUAL_FILTER_NAME,"Low quality"),
        "PASS"=>("PASS","Site contains at least one allele that passes filters"),
        NAY_FROM_YNG=>(NAY_FROM_YNG,"Considered a NAY in the Yay, Nay, Grey table"),
        EXCESS_ALLELES=>(EXCESS_ALLELES,"Site has an excess of alternate alleles based on the input threshold"),
        NO_HQ_GENOTYPES=>(NO_HQ_GENOTYPES,"Site has no high quality variant genotypes"),
        EXCESS_HET_KEY=>(EXCESS_HET_KEY,"Site has excess het value larger than the threshold"),
        ALIGNMENT_ARTIFACT_FILTER_NAME=>(ALIGNMENT_ARTIFACT_FILTER_NAME,"Alignment artifact"),
        CLUSTERED_EVENTS_FILTER_NAME=>(CLUSTERED_EVENTS_FILTER_NAME,"Clustered events observed in the tumor"),
        GERMLINE_RISK_FILTER_NAME=>(GERMLINE_RISK_FILTER_NAME,"Evidence indicates this site is germline, not somatic"),
        PON_FILTER_NAME=>(PON_FILTER_NAME,"Blacklisted site in panel of normals"),
        TUMOR_EVIDENCE_FILTER_NAME=>(TUMOR_EVIDENCE_FILTER_NAME,"Mutation does not meet likelihood threshold"),
        POLYMERASE_SLIPPAGE=>(POLYMERASE_SLIPPAGE,"Site filtered due to contraction of short tandem repeat region"),
        MULTIALLELIC_FILTER_NAME=>(MULTIALLELIC_FILTER_NAME,"Site filtered because too many alt alleles pass tumor LOD"),
        STRAND_ARTIFACT_FILTER_NAME=>(STRAND_ARTIFACT_FILTER_NAME,"Evidence for alt allele comes from one read direction only"),
        ARTIFACT_IN_NORMAL_FILTER_NAME=>(ARTIFACT_IN_NORMAL_FILTER_NAME,"artifact_in_normal"),
        MEDIAN_BASE_QUALITY_FILTER_NAME=>(MEDIAN_BASE_QUALITY_FILTER_NAME,"alt median base quality"),
        MEDIAN_MAPPING_QUALITY_FILTER_NAME=>(MEDIAN_MAPPING_QUALITY_FILTER_NAME,"ref - alt median mapping quality"),
        MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME=>(MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME,"abs(ref - alt) median fragment length"),
        READ_POSITION_FILTER_NAME=>(READ_POSITION_FILTER_NAME,"median distance of alt variants from end of reads"),
        CONTAMINATION_FILTER_NAME=>(CONTAMINATION_FILTER_NAME,"contamination"),
        DUPLICATED_EVIDENCE_FILTER_NAME=>(DUPLICATED_EVIDENCE_FILTER_NAME,"evidence for alt allele is overrepresented by apparent duplicates"),
        READ_ORIENTATION_ARTIFACT_FILTER_NAME=>(READ_ORIENTATION_ARTIFACT_FILTER_NAME,"orientation bias detected by the orientation bias mixture model"),
        BAD_HAPLOTYPE_FILTER_NAME=>(BAD_HAPLOTYPE_FILTER_NAME,"Variant near filtered variant on same haplotype."),
        STRICT_STRAND_BIAS_FILTER_NAME=>(STRICT_STRAND_BIAS_FILTER_NAME,"Evidence for alt allele is not represented in both directions"),
        N_RATIO_FILTER_NAME=>(N_RATIO_FILTER_NAME,"Ratio of N to alt exceeds specified ratio"),
        ALLELE_FRACTION_FILTER_NAME=>(ALLELE_FRACTION_FILTER_NAME,"Allele fraction is below specified threshold"),
        POSSIBLE_NUMT_FILTER_NAME=>(POSSIBLE_NUMT_FILTER_NAME,"Allele depth is below expected coverage of NuMT in autosome"),
        LOW_HET_FILTER_NAME=>(LOW_HET_FILTER_NAME,"All low heteroplasmy sites are filtered when at least x low het sites pass all other filters"),
        FAIL=>(FAIL,"Fail the site if all alleles fail but for different reasons."),
        SITE_LEVEL_FILTERS=>(SITE_LEVEL_FILTERS,"There are no allele specific filters that apply to this allele. Only site level filters apply."),
        _=>return Err(native_error(env,"java.lang.IllegalStateException","java/lang/IllegalStateException",&format!("No VCF FILTER header line found for key {name}"),&[Site::new("org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines","getFilterLine","GATKVCFHeaderLines.java",48)])?),
    };
    static FILTER_LINES: OnceLock<Mutex<HashMap<&'static str, GlobalRef>>> = OnceLock::new();
    let mut registry = FILTER_LINES
        .get_or_init(Mutex::default)
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some(line) = registry.get(key) {
        return Ok(env.new_local_ref(line)?);
    }
    let id = env.new_string(key)?;
    let doc = env.new_string(description)?;
    let line = env.new_object(
        "htsjdk/variant/vcf/VCFFilterHeaderLine",
        "(Ljava/lang/String;Ljava/lang/String;)V",
        &[(&id).into(), (&doc).into()],
    )?;
    registry.insert(key, env.new_global_ref(&line)?);
    Ok(line)
}

// The INFO and FORMAT namespaces are distinct, including when their IDs match.
// Keep the insertion order of each Java LinkedHashMap for getAll*Lines.
#[derive(Clone, Copy)]
enum Count {
    Fixed(i32),
    Variable(&'static str),
}
use Count::{Fixed, Variable};

struct CompoundLine {
    id: &'static str,
    count: Count,
    ty: &'static str,
    description: &'static str,
}
impl CompoundLine {
    const fn new(
        id: &'static str,
        count: Count,
        ty: &'static str,
        description: &'static str,
    ) -> Self {
        Self {
            id,
            count,
            ty,
            description,
        }
    }

    fn construct<'j>(&self, env: &mut JNIEnv<'j>, class: &str) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(12,|env| {
            let id=env.new_string(self.id)?;
            let doc=env.new_string(self.description)?;
            let ty=env.get_static_field("htsjdk/variant/vcf/VCFHeaderLineType",self.ty,"Lhtsjdk/variant/vcf/VCFHeaderLineType;")?.l()?;
            Ok(match self.count {
                Fixed(n)=>env.new_object(class,"(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",&[(&id).into(),n.into(),(&ty).into(),(&doc).into()])?,
                Variable(n)=>{
                    let count=env.get_static_field("htsjdk/variant/vcf/VCFHeaderLineCount",n,"Lhtsjdk/variant/vcf/VCFHeaderLineCount;")?.l()?;
                    env.new_object(class,"(Ljava/lang/String;Lhtsjdk/variant/vcf/VCFHeaderLineCount;Lhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",&[(&id).into(),(&count).into(),(&ty).into(),(&doc).into()])?
                }
            })
        })
    }
}

const FORMAT_CLASS: &str = "htsjdk/variant/vcf/VCFFormatHeaderLine";
const INFO_CLASS: &str = "htsjdk/variant/vcf/VCFInfoHeaderLine";
const STANDARD: &str = "htsjdk/variant/vcf/VCFStandardHeaderLines";
const OWNER: &str = "org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines";

/// A registry belongs to the HTSJDK context that constructed its Java objects.
/// Materialize a line only when requested and preserve its identity on reuse.
#[derive(Default)]
pub struct GATKVCFHeaderLines {
    infoLines: HashMap<&'static str, GlobalRef>,
    formatLines: HashMap<&'static str, GlobalRef>,
}

impl GATKVCFHeaderLines {
    pub fn getInfoLine<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        id: &str,
        lookInVCFStandardLines: bool,
    ) -> HtsResult<JObject<'j>> {
        if let Some(line) = self.infoLines.get(id) {
            return Ok(env.new_local_ref(line)?);
        }
        if let Some(spec) = INFO_LINES.iter().find(|s| s.id == id) {
            let line = spec.construct(env, INFO_CLASS)?;
            self.infoLines.insert(spec.id, env.new_global_ref(&line)?);
            return Ok(line);
        }
        if lookInVCFStandardLines {
            let key = env.new_string(id)?;
            return Ok(env
                .call_static_method(
                    STANDARD,
                    "getInfoLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                    &[(&key).into()],
                )?
                .l()?);
        }
        Err(native_error(
            env,
            "java.lang.IllegalStateException",
            "java/lang/IllegalStateException",
            &format!("No VCF INFO header line found for key {id}"),
            &[Site::new(
                OWNER,
                "getInfoLine",
                "GATKVCFHeaderLines.java",
                24,
            )],
        )?)
    }
    pub fn getFormatLine<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        id: &str,
        lookInVCFStandardLines: bool,
    ) -> HtsResult<JObject<'j>> {
        if let Some(line) = self.formatLines.get(id) {
            return Ok(env.new_local_ref(line)?);
        }
        if let Some(spec) = FORMAT_LINES.iter().find(|s| s.id == id) {
            let line = spec.construct(env, FORMAT_CLASS)?;
            self.formatLines.insert(spec.id, env.new_global_ref(&line)?);
            return Ok(line);
        }
        if lookInVCFStandardLines {
            let key = env.new_string(id)?;
            return Ok(env
                .call_static_method(
                    STANDARD,
                    "getFormatLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",
                    &[(&key).into()],
                )?
                .l()?);
        }
        // GATK uses INFO in the error text even for FORMAT lookups.
        Err(native_error(
            env,
            "java.lang.IllegalStateException",
            "java/lang/IllegalStateException",
            &format!("No VCF INFO header line found for key {id}"),
            &[Site::new(
                OWNER,
                "getFormatLine",
                "GATKVCFHeaderLines.java",
                38,
            )],
        )?)
    }

    pub fn getEquivalentFormatHeaderLine<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        infoFieldKey: &str,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(14,|env| {
            let infoLine=self.getInfoLine(env,infoFieldKey,false)?;
            let fixed=env.call_method(&infoLine,"isFixedCount","()Z",&[])?.z()?;
            let id=env.call_method(&infoLine,"getID","()Ljava/lang/String;",&[])?.l()?;
            let (count,sig)=if fixed {
                (env.call_method(&infoLine,"getCount","()I",&[])?,"(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V")
            }else{
                (env.call_method(&infoLine,"getCountType","()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",&[])?,"(Ljava/lang/String;Lhtsjdk/variant/vcf/VCFHeaderLineCount;Lhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V")
            };
            let ty=env.call_method(&infoLine,"getType","()Lhtsjdk/variant/vcf/VCFHeaderLineType;",&[])?.l()?;
            let doc=env.call_method(&infoLine,"getDescription","()Ljava/lang/String;",&[])?.l()?;
            Ok(env.new_object(FORMAT_CLASS,sig,&[(&id).into(),count.borrow(),(&ty).into(),(&doc).into()])?)
        })
    }

    pub fn getAllInfoLines<'j>(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        all_lines(env, INFO_LINES.iter().map(|s| s.id), |e, id| {
            self.getInfoLine(e, id, false)
        })
    }
    pub fn getAllFormatLines<'j>(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        all_lines(env, FORMAT_LINES.iter().map(|s| s.id), |e, id| {
            self.getFormatLine(e, id, false)
        })
    }
    pub fn getAllFilterLines<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        all_lines(env, FILTER_KEYS.iter().copied(), getFilterLine)
    }
}

fn all_lines<'j>(
    env: &mut JNIEnv<'j>,
    keys: impl Iterator<Item = &'static str>,
    mut get: impl for<'a> FnMut(&mut JNIEnv<'a>, &str) -> HtsResult<JObject<'a>>,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        let values = env.new_object("java/util/ArrayList", "()V", &[])?;
        for key in keys {
            env.with_local_frame(10, |e| -> HtsResult<()> {
                let line = get(e, key)?;
                e.call_method(&values, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
                Ok(())
            })?;
        }
        let copy = env.new_object(
            "java/util/HashSet",
            "(Ljava/util/Collection;)V",
            &[(&values).into()],
        )?;
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "unmodifiableSet",
                "(Ljava/util/Set;)Ljava/util/Set;",
                &[(&copy).into()],
            )?
            .l()?)
    })
}

#[rustfmt::skip]
const INFO_LINES:&[CompoundLine]=&[
CompoundLine::new(SB_TABLE_KEY,Fixed(4),"Integer","Forward/reverse read counts for strand bias tests"),
CompoundLine::new(AC_ADJUSTED_KEY,Variable("A"),"Integer","Allele count for each ALT, adjusted to represent high quality genotypes only"),
CompoundLine::new(MLE_ALLELE_COUNT_KEY,Variable("A"),"Integer","Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed"),
CompoundLine::new(MLE_ALLELE_FREQUENCY_KEY,Variable("A"),"Float","Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed"),
CompoundLine::new(DOWNSAMPLED_KEY,Fixed(0),"Flag","Were any of the samples downsampled?"),
CompoundLine::new(BASE_QUAL_RANK_SUM_KEY,Fixed(1),"Float","Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities"),
CompoundLine::new(AS_BASE_QUAL_RANK_SUM_KEY,Variable("A"),"Float","allele specific Z-score from Wilcoxon rank sum test of each Alt Vs. Ref base qualities"),
CompoundLine::new(AS_RAW_BASE_QUAL_RANK_SUM_KEY,Fixed(1),"String","raw data for allele specific rank sum test of base qualities"),
CompoundLine::new(CLIPPING_RANK_SUM_KEY,Fixed(1),"Float","Z-score From Wilcoxon rank sum test of Alt vs. Ref number of hard clipped bases"),
CompoundLine::new(FISHER_STRAND_KEY,Fixed(1),"Float","Phred-scaled p-value using Fisher's exact test to detect strand bias"),
CompoundLine::new(AS_FISHER_STRAND_KEY,Variable("A"),"Float","allele specific phred-scaled p-value using Fisher's exact test to detect strand bias of each alt allele"),
CompoundLine::new(AS_SB_TABLE_KEY,Fixed(1),"String","Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |."),
CompoundLine::new(AS_SBP_TABLE_KEY,Fixed(1),"String","Allele-specific forward/reverse read counts for strand bias tests (with probability). Includes the reference and alleles separated by |."),
CompoundLine::new(NOCALL_CHROM_KEY,Fixed(1),"Integer","Number of no-called samples"),
CompoundLine::new(GQ_MEAN_KEY,Fixed(1),"Float","Mean of all GQ values"),
CompoundLine::new(GQ_STDEV_KEY,Fixed(1),"Float","Standard deviation of all GQ values"),
CompoundLine::new(HAPLOTYPE_SCORE_KEY,Fixed(1),"Float","Consistency of the site with at most two segregating haplotypes"),
CompoundLine::new(INBREEDING_COEFFICIENT_KEY,Fixed(1),"Float","Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation"),
CompoundLine::new(AS_INBREEDING_COEFFICIENT_KEY,Variable("A"),"Float","Allele-specific inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation"),
CompoundLine::new(EXCESS_HET_KEY,Fixed(1),"Float","Phred-scaled p-value for exact test of excess heterozygosity"),
CompoundLine::new(RAW_GENOTYPE_COUNT_KEY,Fixed(3),"Integer","Counts of genotypes w.r.t. the reference allele in the following order: 0/0, 0/*, */*, i.e. all alts lumped together; for use in calculating excess heterozygosity"),
CompoundLine::new(LIKELIHOOD_RANK_SUM_KEY,Fixed(1),"Float","Z-score from Wilcoxon rank sum test of Alt Vs. Ref haplotype likelihoods"),
CompoundLine::new(MAP_QUAL_RANK_SUM_KEY,Fixed(1),"Float","Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities"),
CompoundLine::new(AS_MAP_QUAL_RANK_SUM_KEY,Variable("A"),"Float","Allele-specific Mapping Quality Rank Sum"),
CompoundLine::new(MAPPING_QUALITY_DEPTH_DEPRECATED,Fixed(1),"Integer","Depth over variant samples for better MQ calculation (deprecated -- use RAW_MQandDP instead.)"),
CompoundLine::new(RAW_RMS_MAPPING_QUALITY_DEPRECATED,Fixed(1),"Float","Raw data for RMS Mapping Quality (deprecated -- use RAW_MQandDP instead.)"),
CompoundLine::new(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,Fixed(2),"Integer","Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation."),
CompoundLine::new(AS_RAW_RMS_MAPPING_QUALITY_KEY,Fixed(1),"String","Allele-specfic raw data for RMS Mapping Quality"),
CompoundLine::new(AS_RMS_MAPPING_QUALITY_KEY,Variable("A"),"Float","Allele-specific RMS Mapping Quality"),
CompoundLine::new(AS_RAW_MAP_QUAL_RANK_SUM_KEY,Fixed(1),"String","Allele-specfic raw data for Mapping Quality Rank Sum"),
CompoundLine::new(AS_FILTER_STATUS_KEY,Variable("A"),"String","Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles."),
CompoundLine::new(AS_CULPRIT_KEY,Variable("A"),"String","For each alt allele, the annotation which was the worst performing in the Gaussian mixture model, likely the reason why the variant was filtered out"),
CompoundLine::new(AS_VQS_LOD_KEY,Variable("A"),"String","For each alt allele, the log odds of being a true variant versus being false under the trained gaussian mixture model"),
CompoundLine::new(AS_VQS_SENS_KEY,Variable("A"),"String","For each alt allele, the calibration sensitivity threshold of being a true variant versus being false under the trained gaussian mixture model"),
CompoundLine::new(AS_YNG_STATUS_KEY,Variable("A"),"String","For each alt allele, the yay/nay/grey status (yay are known good alleles, nay are known false positives, grey are unknown)"),
CompoundLine::new(TRANSMITTED_SINGLETON,Fixed(1),"String","Possible transmitted singleton (site with AC=2 from parent and child). Parent ID is listed."),
CompoundLine::new(NON_TRANSMITTED_SINGLETON,Fixed(1),"String","Possible non transmitted singleton (site with AC=1 in just one parent). Parent ID is listed."),
CompoundLine::new(HI_CONF_DENOVO_KEY,Fixed(1),"String","High confidence possible de novo mutation (GQ >= 20 for all trio members)=[comma-delimited list of child samples]"),
CompoundLine::new(LO_CONF_DENOVO_KEY,Fixed(1),"String","Low confidence possible de novo mutation (GQ >= 10 for child, GQ > 0 for parents)=[comma-delimited list of child samples]"),
CompoundLine::new(QUAL_BY_DEPTH_KEY,Fixed(1),"Float","Variant Confidence/Quality by Depth"),
CompoundLine::new(AS_QUAL_BY_DEPTH_KEY,Variable("A"),"Float","Allele-specific Variant Confidence/Quality by Depth"),
CompoundLine::new(AS_QUAL_KEY,Fixed(1),"Float","Allele-specific Variant Qual Score"),
CompoundLine::new(AS_RAW_QUAL_APPROX_KEY,Fixed(1),"String","Allele-specific QUAL approximations"),
CompoundLine::new(RAW_QUAL_APPROX_KEY,Fixed(1),"Integer","Sum of PL[0] values; used to approximate the QUAL score"),
CompoundLine::new(VARIANT_DEPTH_KEY,Fixed(1),"Integer","(informative) depth over variant genotypes"),
CompoundLine::new(AS_VARIANT_DEPTH_KEY,Fixed(1),"String","Allele-specific (informative) depth over variant genotypes -- including ref, RAW format"),
CompoundLine::new(AS_ALT_ALLELE_DEPTH_KEY,Variable("A"),"Integer","Allele-specific (informative) depth for alt alleles over variant genotypes; effectively sum of ADs"),
CompoundLine::new(READ_POS_RANK_SUM_KEY,Fixed(1),"Float","Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias"),
CompoundLine::new(AS_READ_POS_RANK_SUM_KEY,Variable("A"),"Float","allele specific Z-score from Wilcoxon rank sum test of each Alt vs. Ref read position bias"),
CompoundLine::new(AS_RAW_READ_POS_RANK_SUM_KEY,Fixed(1),"String","allele specific raw data for rank sum test of read position bias"),
CompoundLine::new(SAMPLE_LIST_KEY,Variable("UNBOUNDED"),"String","List of polymorphic samples"),
CompoundLine::new(STRAND_ODDS_RATIO_KEY,Fixed(1),"Float","Symmetric Odds Ratio of 2x2 contingency table to detect strand bias"),
CompoundLine::new(AS_STRAND_ODDS_RATIO_KEY,Variable("A"),"Float","Allele specific strand Odds Ratio of 2x|Alts| contingency table to detect allele specific strand bias"),
CompoundLine::new(AS_STRAND_ODDS_RATIO_PROB_KEY,Variable("A"),"Float","Allele specific strand Odds Ratio of 2x|Alts| contingency table to detect allele specific strand bias (using probability)"),
CompoundLine::new(STR_PRESENT_KEY,Fixed(0),"Flag","Variant is a short tandem repeat"),
CompoundLine::new(REPEAT_UNIT_KEY,Fixed(1),"String","Tandem repeat unit (bases)"),
CompoundLine::new(REPEATS_PER_ALLELE_KEY,Variable("R"),"Integer","Number of times tandem repeat unit is repeated, for each allele (including reference)"),
CompoundLine::new(NUMBER_OF_DISCOVERED_ALLELES_KEY,Fixed(1),"Integer","Number of alternate alleles discovered (but not necessarily genotyped) at this site"),
CompoundLine::new(ORIGINAL_AC_KEY,Variable("A"),"Integer","Original AC"),
CompoundLine::new(ORIGINAL_AF_KEY,Variable("A"),"Float","Original AF"),
CompoundLine::new(ORIGINAL_AN_KEY,Fixed(1),"Integer","Original AN"),
CompoundLine::new(ORIGINAL_DP_KEY,Fixed(1),"Integer","Original DP"),
CompoundLine::new(VQS_LOD_KEY,Fixed(1),"Float","Log odds of being a true variant versus being false under the trained gaussian mixture model"),
CompoundLine::new(CNN_1D_KEY,Fixed(1),"Float","Log odds of being a true variant versus being false under the trained 1D Convolutional Neural Network"),
CompoundLine::new(CNN_2D_KEY,Fixed(1),"Float","Log odds of being a true variant versus being false under the trained 2D Convolutional Neural Network"),
CompoundLine::new(CULPRIT_KEY,Fixed(1),"String","The annotation which was the worst performing in the Gaussian mixture model, likely the reason why the variant was filtered out"),
CompoundLine::new(POSITIVE_LABEL_KEY,Fixed(1),"Flag","This variant was used to build the positive training set of good variants"),
CompoundLine::new(NEGATIVE_LABEL_KEY,Fixed(1),"Flag","This variant was used to build the negative training set of bad variants"),
CompoundLine::new(GENOTYPE_AND_VALIDATE_STATUS_KEY,Fixed(1),"String","Value from the validation VCF"),
CompoundLine::new(INTERVAL_GC_CONTENT_KEY,Fixed(1),"Float","GC Content of the interval"),
CompoundLine::new(GENOTYPE_PRIOR_KEY,Variable("G"),"Integer","Genotype Likelihood Prior"),
CompoundLine::new(BASE_QUAL_HISTOGRAM_KEY,Variable("A"),"Integer","Base quality counts for each allele represented sparsely as alternating entries of qualities and counts for each allele.For example [10,1,0,20,0,1] means one ref base with quality 10 and one alt base with quality 20."),
CompoundLine::new(TREE_SCORE,Fixed(1),"Float","Score from single sample filtering with random forest model."),
CompoundLine::new(EVENT_COUNT_IN_HAPLOTYPE_KEY,Variable("A"),"Integer","Number of somatic events in best supporting haplotype for each alt allele"),
CompoundLine::new(EVENT_COUNT_IN_REGION_KEY,Fixed(1),"Integer","Number of potential somatic events in the assembly region"),
CompoundLine::new(NORMAL_LOG_10_ODDS_KEY,Variable("A"),"Float","Normal log 10 likelihood ratio of diploid het or hom alt genotypes"),
CompoundLine::new(TUMOR_LOG_10_ODDS_KEY,Variable("A"),"Float","Log 10 likelihood ratio score of variant existing versus not existing"),
CompoundLine::new(IN_PON_KEY,Fixed(0),"Flag","site found in panel of normals"),
CompoundLine::new(POPULATION_AF_KEY,Variable("A"),"Float","negative log 10 population allele frequencies of alt alleles"),
CompoundLine::new(GERMLINE_QUAL_KEY,Fixed(1),"Integer","Phred-scaled quality that alt alleles are not germline variants"),
CompoundLine::new(SEQUENCING_QUAL_KEY,Fixed(1),"Integer","Phred-scaled quality that alt alleles are not sequencing errors"),
CompoundLine::new(POLYMERASE_SLIPPAGE_QUAL_KEY,Fixed(1),"Integer","Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors"),
CompoundLine::new(STRAND_QUAL_KEY,Fixed(1),"Integer","Phred-scaled quality of strand bias artifact"),
CompoundLine::new(CONTAMINATION_QUAL_KEY,Fixed(1),"Float","Phred-scaled qualities that alt allele are not due to contamination"),
CompoundLine::new(READ_ORIENTATION_QUAL_KEY,Fixed(1),"Float","Phred-scaled qualities that alt allele are not due to read orientation artifact"),
CompoundLine::new(NORMAL_ARTIFACT_LOG_10_ODDS_KEY,Variable("A"),"Float","Log 10 odds of artifact in normal with same allele fraction as tumor"),
CompoundLine::new(ORIGINAL_CONTIG_MISMATCH_KEY,Fixed(1),"Integer","Number of alt reads whose original alignment doesn't match the current contig."),
CompoundLine::new(N_COUNT_KEY,Fixed(1),"Integer","Count of N bases in the pileup"),
CompoundLine::new(AS_UNIQUE_ALT_READ_SET_COUNT_KEY,Variable("A"),"Integer","Number of reads with unique start and mate end positions for each alt at a variant site"),
CompoundLine::new(MEDIAN_BASE_QUALITY_KEY,Variable("R"),"Integer","median base quality by allele"),
CompoundLine::new(MEDIAN_FRAGMENT_LENGTH_KEY,Variable("R"),"Integer","median fragment length by allele"),
CompoundLine::new(MEDIAN_MAPPING_QUALITY_KEY,Variable("R"),"Integer","median mapping quality by allele"),
CompoundLine::new(MEDIAN_READ_POSITON_KEY,Variable("A"),"Integer","median distance from end of read"),
CompoundLine::new(UNITIG_SIZES_KEY,Variable("UNBOUNDED"),"Integer","Sizes of reassembled unitigs"),
CompoundLine::new(JOINT_ALIGNMENT_COUNT_KEY,Fixed(1),"Integer","Number of joint alignments"),
CompoundLine::new(ALIGNMENT_SCORE_DIFFERENCE_KEY,Fixed(1),"Integer","Difference in alignment score between best and next-best alignment"),
CompoundLine::new(EXT_COLLAPSED_KEY,Fixed(1),"Integer","Indicates longer hmer collapsing took place (this is a flow-based specific tag)"),
CompoundLine::new(POSSIBLE_FP_ADJACENT_TP_KEY,Fixed(1),"Flag","Indicates a locus where false positive allele might be affecting a true positive allele"),
CompoundLine::new(FLOW_INDEL_CLASSIFY,Variable("A"),"String","Flow: indel class: ins, del, NA"),
CompoundLine::new(FLOW_INDEL_LENGTH,Variable("A"),"Integer","Flow: length of indel"),
CompoundLine::new(FLOW_HMER_INDEL_LENGTH,Variable("A"),"Integer","Flow: length of the hmer indel, if so"),
CompoundLine::new(FLOW_HMER_INDEL_NUC,Variable("A"),"String","Flow: nucleotide of the hmer indel, if so"),
CompoundLine::new(FLOW_LEFT_MOTIF,Variable("A"),"String","Flow: motif to the left of the indel"),
CompoundLine::new(FLOW_RIGHT_MOTIF,Variable("A"),"String","Flow: motif to the right of the indel"),
CompoundLine::new(FLOW_GC_CONTENT,Fixed(1),"Float","Flow: percentage of G or C in the window around hmer"),
CompoundLine::new(FLOW_CYCLESKIP_STATUS,Variable("A"),"String","Flow: cycle skip status: cycle-skip, possible-cycle-skip, non-skip"),
CompoundLine::new(FLOW_VARIANT_TYPE,Fixed(1),"String","Flow: type of variant: SNP/NON-H-INDEL/H-INDEL"),
CompoundLine::new(REFERENCE_BASES_KEY,Fixed(1),"String","local reference bases."),
CompoundLine::new(HAPLOTYPE_EQUIVALENCE_COUNTS_KEY,Variable("UNBOUNDED"),"Integer","Counts of support for haplotype groups excluding difference at the site in question."),
CompoundLine::new(HAPLOTYPE_COMPLEXITY_KEY,Variable("A"),"Integer","Edit distances of each alt allele's most common supporting haplotype from closest germline haplotype, excluding differences at the site in question."),
CompoundLine::new(HAPLOTYPE_DOMINANCE_KEY,Variable("A"),"Float","For each alt allele, fraction of read support that best fits the most-supported haplotype containing the allele"),
CompoundLine::new(HAPLOTYPES_BEFORE_FILTERING_KEY,Fixed(1),"Integer","Haplotypes detected by the assembly region before haplotype filtering is applied"),
CompoundLine::new(HAPLOTYPES_FILTERED_KEY,Fixed(1),"Integer","Haplotypes filtered out by the haplotype filtering code"),
];
#[rustfmt::skip]
const FORMAT_LINES:&[CompoundLine]=&[
CompoundLine::new(ALLELE_BALANCE_KEY,Fixed(1),"Float","Allele balance for each het genotype"),
CompoundLine::new(MAPPING_QUALITY_ZERO_BY_SAMPLE_KEY,Fixed(1),"Integer","Number of Mapping Quality Zero Reads per sample"),
CompoundLine::new(STRAND_COUNT_BY_SAMPLE_KEY,Variable("UNBOUNDED"),"Integer","Number of reads on the forward and reverse strand supporting each allele (including reference)"),
CompoundLine::new(STRAND_BIAS_BY_SAMPLE_KEY,Fixed(4),"Integer","Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias."),
CompoundLine::new(HAPLOTYPE_CALLER_PHASING_ID_KEY,Fixed(1),"String","Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group"),
CompoundLine::new(HAPLOTYPE_CALLER_PHASING_GT_KEY,Fixed(1),"String","Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles"),
CompoundLine::new(MIN_DP_FORMAT_KEY,Fixed(1),"Integer","Minimum DP observed within the GVCF block"),
CompoundLine::new(REFERENCE_GENOTYPE_QUALITY,Fixed(1),"Integer","Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)"),
CompoundLine::new(TRANSMISSION_PROBABILITY_KEY,Fixed(1),"Integer","Phred score of the genotype combination and phase given that the genotypes are correct"),
CompoundLine::new(PHRED_SCALED_POSTERIORS_KEY,Variable("G"),"Integer","Phred-scaled Posterior Genotype Probabilities"),
CompoundLine::new(JOINT_LIKELIHOOD_TAG_NAME,Fixed(1),"Integer","Phred-scaled joint likelihood of the genotype combination (before applying family priors)"),
CompoundLine::new(JOINT_POSTERIOR_TAG_NAME,Fixed(1),"Integer","Phred-scaled joint posterior probability of the genotype combination (after applying family priors)"),
CompoundLine::new(ALLELE_FRACTION_KEY,Variable("A"),"Float","Allele fractions of alternate alleles in the tumor"),
CompoundLine::new(F1R2_KEY,Variable("R"),"Integer","Count of reads in F1R2 pair orientation supporting each allele"),
CompoundLine::new(F2R1_KEY,Variable("R"),"Integer","Count of reads in F2R1 pair orientation supporting each allele"),
CompoundLine::new(FEATURIZED_READ_SETS_KEY,Variable("UNBOUNDED"),"Integer","Featurized read sets by allele for Mutect3 training"),
CompoundLine::new(FRAGMENT_ALLELE_DEPTHS,Variable("R"),"Integer","Count of fragments supporting each allele."),
CompoundLine::new(FEATURIZED_READ_SETS_COUNTS_KEY,Variable("R"),"Integer","Counts by allele of reads contributing to the featurized read sets annotation"),
CompoundLine::new(TUMOR_LOG_10_ODDS_KEY,Variable("A"),"Float","Log 10 likelihood ratio score of variant existing versus not existing"),
];
const FILTER_KEYS: &[&str] = &[
    LOW_QUAL_FILTER_NAME,
    "PASS",
    NAY_FROM_YNG,
    EXCESS_ALLELES,
    NO_HQ_GENOTYPES,
    EXCESS_HET_KEY,
    ALIGNMENT_ARTIFACT_FILTER_NAME,
    CLUSTERED_EVENTS_FILTER_NAME,
    GERMLINE_RISK_FILTER_NAME,
    PON_FILTER_NAME,
    TUMOR_EVIDENCE_FILTER_NAME,
    POLYMERASE_SLIPPAGE,
    MULTIALLELIC_FILTER_NAME,
    STRAND_ARTIFACT_FILTER_NAME,
    ARTIFACT_IN_NORMAL_FILTER_NAME,
    MEDIAN_BASE_QUALITY_FILTER_NAME,
    MEDIAN_MAPPING_QUALITY_FILTER_NAME,
    MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME,
    READ_POSITION_FILTER_NAME,
    CONTAMINATION_FILTER_NAME,
    DUPLICATED_EVIDENCE_FILTER_NAME,
    READ_ORIENTATION_ARTIFACT_FILTER_NAME,
    BAD_HAPLOTYPE_FILTER_NAME,
    STRICT_STRAND_BIAS_FILTER_NAME,
    N_RATIO_FILTER_NAME,
    ALLELE_FRACTION_FILTER_NAME,
    POSSIBLE_NUMT_FILTER_NAME,
    LOW_HET_FILTER_NAME,
    FAIL,
    SITE_LEVEL_FILTERS,
];
