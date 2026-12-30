use crate::{failure::{Failure,HtsResult}, flow_based_argument_collection_native::{doubleArg,integerArg,non_nullable},
    queryname_sam::scalarGATKPath, read_input_argument_collection::{bindReadValidationStringency,BoundReadPaths}};
use ruhtsjdk::htsjdk::{io::HtsPath,samtools::ValidationStringency};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec,ParsedArguments};

pub(super) const FIELDS: &[(&str,Option<&str>)] = &[
    ("paired-input",None),("unpaired-input",None),("output",None),
    ("scores-output",None),("taxonomy-file",None),("min-score-identity",Some("0.9")),
    ("identity-margin",Some("0.02")),("divide-by-genome-length",Some("false")),
    ("not-normalized-by-kingdom",Some("false")),("score-warnings",None),
    ("score-reads-per-partition-estimate",Some("200000")),("score-metrics",None),
];
pub(super) struct Options {
    pub reference:Option<HtsPath>, pub inputs:Vec<HtsPath>, pub policy:ValidationStringency,
    pub identity:f64, pub margin:f64, pub estimate:i32, pub split:i32, pub reducers:i32,
}
pub(super) fn string<'a>(args:&'a ParsedArguments<'_>,name:&str)->Option<&'a str> {
    args.get(name).filter(|value|*value!="null")
}
pub(super) fn specs()->Vec<Spec<'static>> {
    let mut specs=vec![
        Spec::new("paired-input","",false,false),Spec::new("unpaired-input","",false,false),
        Spec::new("scores-output","SO",false,false).required(),
        Spec::new("taxonomy-file","T",false,false).required(),
        Spec::new("min-score-identity","min-score-identity",false,false),
        Spec::new("identity-margin","identity-margin",false,false),
        Spec::new("divide-by-genome-length","divide-by-genome-length",true,false),
        Spec::new("not-normalized-by-kingdom","not-normalized-by-kingdom",true,false),
        Spec::new("score-warnings","SW",false,false),
        Spec::new("score-reads-per-partition-estimate","score-reads-per-partition-estimate",false,false),
        Spec::new("score-metrics","SM",false,false),
    ];
    for mut spec in crate::read_walker_native::ARGS.iter().copied() {
        if matches!(spec.name,"verbosity"|"QUIET"|"tmp-dir"|"add-output-sam-program-record"|
            "add-output-vcf-command-line"|"disable-bam-index-caching") {continue;}
        if matches!(spec.name,"input"|"read-index"|"reference") {spec.required=false;spec.taggable=true;}
        specs.push(spec);
    }
    specs.extend(crate::read_walker_native::library::ARGUMENTS.iter().map(|(spec,_)|*spec));
    specs.extend(crate::reads_spark_sink::ARGUMENTS);
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend([
        Spec::new("program-name","",false,false),Spec::new("bam-partition-size","",false,false),
        Spec::new("use-nio","",true,false),Spec::new("create-output-variant-index","OVI",true,false),
        Spec::new("add-output-vcf-command-line","add-output-vcf-command-line",true,false),
    ]);
    specs
}
fn fraction(args:&ParsedArguments<'_>,name:&str,default:f64)->HtsResult<f64> {
    if args.get(name)==Some("null") {
        return Err(non_nullable(&format!("{name}/{name}")));
    }
    let value=doubleArg(args,name,default)?;
    // Barclay compares the two limits separately; NaN is not excluded here.
    if value<0.0 || value>1.0 {
        return Err(Failure(1,format!("Argument {name} has a bad value: {}. allowed range [0.0, 1.0].",
            rupicard_jdk::java::lang::double::toString(value))));
    }
    Ok(value)
}
pub(super) fn bind(args:&ParsedArguments<'_>)->HtsResult<Options> {
    let identity=fraction(args,"min-score-identity",0.9)?;
    let margin=fraction(args,"identity-margin",0.02)?;
    if args.get("score-reads-per-partition-estimate")==Some("null") {
        return Err(non_nullable("score-reads-per-partition-estimate/score-reads-per-partition-estimate"));
    }
    let estimate=integerArg(args,"score-reads-per-partition-estimate",200000)?;
    if estimate<1 {return Err(Failure(1,format!("Argument score-reads-per-partition-estimate has a bad value: {estimate}. minimum allowed value 1")));}
    let reference=crate::reference_input_argument_collection::referenceSpecifier(scalarGATKPath(args,"reference"))?;
    let inputs=BoundReadPaths::bindOptionalInputs(args)?;
    BoundReadPaths::bindIndices(args)?;
    let policy=bindReadValidationStringency(args)?.unwrap_or(ValidationStringency::DEFAULT_STRINGENCY);
    let reducers=integerArg(args,"num-reducers",0)?;
    for name in ["bam-partition-size","splitting-index-granularity"] {
        if args.get(name)==Some("null") {return Err(non_nullable(name));}
    }
    let split=crate::gatk_spark_tool::bamPartitionSplitSize(args)?;
    crate::reads_spark_sink::splittingIndexGranularity(args)?;
    crate::reads_spark_sink::validateShardOptions(args)?;
    // Inherited filters are bound and checked, but the custom input RDDs use
    // only PSUtils.primaryReads and do not execute these filters.
    crate::read_walker_native::sam::resolveReadFiltersWithStringency(args,&["WellformedReadFilter"],0,None,None,false)?;
    Ok(Options{reference,inputs,policy,identity,margin,estimate,split,reducers})
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;
    #[test]
    fn custom_inputs_do_not_become_inherited_reads() {
        let specs=specs();let parser=CommandLineArgumentParser::new(&specs);
        let args=parser.parseArguments(&["--paired-input","pairs.bam","-SO","scores.tsv","-T","taxonomy.db"].map(str::to_owned)).unwrap();
        let options=bind(&args).unwrap();
        assert!(options.inputs.is_empty());assert_eq!(options.identity,0.9);assert_eq!(options.estimate,200000);
        assert_eq!(string(&args,"paired-input"),Some("pairs.bam"));
    }
}
