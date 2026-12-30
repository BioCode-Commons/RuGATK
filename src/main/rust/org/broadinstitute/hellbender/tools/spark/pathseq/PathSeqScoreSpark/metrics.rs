use crate::{failure::{Failure,HtsResult},ps_scorer::HITS_TAG};
use ruhtsjdk::htsjdk::samtools::{SAMRecord,metrics::{MetricBase,MetricField,MetricsFile,StringHeader},util::FormatValue};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(super) fn count(reads:&[SAMRecord],mapped:bool)->HtsResult<i64> {
    let mut count=0i64;
    for read in reads {
        if !mapped || read.getAttribute(HITS_TAG).map_err(|e|Failure(3,e.to_string()))?.is_some() {
            count=count.wrapping_add(1);
        }
    }
    Ok(count)
}
pub(super) fn file(args:&ParsedArguments<'_>)->HtsResult<MetricsFile<i64>> {
    let mut file=MetricsFile::new();
    let mut fields=super::options::FIELDS.to_vec();
    fields.extend([
        ("reference",None),("input",None),("read-index",None),("read-validation-stringency",Some("SILENT")),
        ("intervals",None),("exclude-intervals",None),("interval-set-rule",Some("UNION")),
        ("interval-padding",Some("0")),("interval-exclusion-padding",Some("0")),("interval-merging-rule",Some("ALL")),
        ("bam-partition-size",Some("0")),("use-nio",Some("false")),
        ("disable-sequence-dictionary-validation",Some("false")),("add-output-vcf-command-line",Some("true")),
        ("sharded-output",Some("false")),("output-shard-tmp-dir",None),("num-reducers",Some("0")),
        ("create-output-bam-index",Some("true")),("output-cram-version",Some("3.1")),
        ("create-output-bam-splitting-index",Some("true")),("splitting-index-granularity",Some("4096")),
        ("create-output-variant-index",Some("true")),("program-name",None),
        ("spark-master",Some("local[*]")),("conf",None),("spark-verbosity",None),("tmp-dir",None),
    ]);
    let headers=[crate::queryname_sam::getCommandLineWithSpecialArguments(super::TOOL,args,&fields,false),
        format!("Started on: {}",crate::abstract_concordance_walker::getDateTimeForDisplay()?)];
    for header in headers {
        file.addHeader(StringHeader::withValue(&header).map_err(|e|Failure(3,e.to_string()))?);
    }
    Ok(file)
}
pub(super) fn close(mut file:MetricsFile<i64>,path:&str,counts:Option<(i64,i64)>)->HtsResult<()> {
    let (mapped,unmapped)=counts.map_or((FormatValue::Null,FormatValue::Null),|(total,mapped)|
        (FormatValue::Long(mapped),FormatValue::Long(total.wrapping_sub(mapped))));
    file.addMetric(MetricBase::withFields(
        "org.broadinstitute.hellbender.tools.spark.pathseq.loggers.PSScoreMetrics",
        [MetricField::new("MAPPED_READS",mapped),MetricField::new("UNMAPPED_READS",unmapped)],
    ));
    crate::metrics_utils::saveMetrics(&file,path)
}
