//! Acceptance-only fixed-probability filters for the real final-pass engine.
use gatk_rs::{failure::Failure, mutect2_filter::Mutect2Filter,
    mutect_error_type::ErrorType, error_probabilities::ErrorProbabilities,
    filtering_output_stats_native::FilteringOutputStats,
    mutect2_filtering_engine_native::applyFiltersAndAccumulateOutputStats};
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext,vcf::{VCFFileReader,VCFReader,VCFEncoder}};
use std::{io::Write,path::Path};
struct FixedFilter {site:bool,kind:ErrorType,name:&'static str,annotation:Option<&'static str>,required:&'static [&'static str],probabilities:Vec<f64>}
impl Mutect2Filter for FixedFilter {
    fn isVariantFilter(&self)->bool{self.site}
    fn errorType(&self)->ErrorType{self.kind}
    fn filterName(&self)->&'static str{self.name}
    fn phredScaledPosteriorAnnotationName(&self)->Option<&'static str>{self.annotation}
    fn requiredInfoAnnotations(&self)->&'static [&'static str]{self.required}
    fn errorProbabilities(&self,_:&VariantContext)->Result<Vec<f64>,Failure>{Ok(self.probabilities.clone())}
}
fn main(){
    let args=std::env::args().collect::<Vec<_>>();
    let result=(||->Result<(),Failure>{
        let io=|e:std::io::Error|Failure(3,e.to_string());
        let text=std::fs::read_to_string(&args[2]).map_err(io)?;
        let mut filters:Vec<Box<dyn Mutect2Filter>>=Vec::new();
        for line in text.lines(){
            if line.is_empty(){continue;}
            let fields=line.split('\t').collect::<Vec<_>>();
            let kind=match fields[1]{"ARTIFACT"=>ErrorType::ARTIFACT,"NON_SOMATIC"=>ErrorType::NON_SOMATIC,"SEQUENCING"=>ErrorType::SEQUENCING,_=>return Err(Failure(3,"Invalid fixture error category".into()))};
            // Tiny per-process test descriptors must satisfy the production
            // metadata trait's static string contract; never used by the CLI.
            let name:&'static str=Box::leak(fields[2].to_owned().into_boxed_str());
            let annotation=if fields[3]=="-"{None}else{Some(&*Box::leak(fields[3].to_owned().into_boxed_str()))};
            let required:&'static [&'static str]=if fields[4]=="-"{&[]}else{&["REQ"]};
            let probabilities=if fields[5]=="-"{Vec::new()}else{fields[5].split(',').map(|s|s.parse::<f64>().map_err(|e|Failure(3,e.to_string()))).collect::<Result<Vec<_>,_>>()?};
            filters.push(Box::new(FixedFilter{site:fields[0]=="V",kind,name,annotation,required,probabilities}));
        }
        let threshold=args[3].parse::<f64>().map_err(|e|Failure(3,e.to_string()))?;
        let mut reader=VCFFileReader::withRequirement(&args[1],false).map_err(io)?;
        let header=reader.getFileHeader().clone();
        let encoder=VCFEncoder::new(header,true,true);
        let mut output=std::fs::File::create(format!("{}.records.vcf",args[4])).map_err(io)?;
        let mut stats=FilteringOutputStats::new(&filters);
        {
            let mut iter=reader.iterator().map_err(io)?;
            for result in &mut iter {
                let vc=result.map_err(io)?;
                let errors=ErrorProbabilities::new(&filters,&vc)?;
                let filtered=applyFiltersAndAccumulateOutputStats(&vc,&errors,&mut stats,threshold)?;
                let line=encoder.encode(&filtered).map_err(|e|Failure(3,e.to_string()))?;
                writeln!(output,"{line}").map_err(io)?;
            }
        }
        reader.close().map_err(io)?;
        stats.writeFilteringStats(Path::new(&format!("{}.stats.tsv",args[4])),threshold,&[])
    })();
    if let Err(error)=result{eprintln!("PROBE_FAILURE_STATUS {}",error.0);eprintln!("{error}");std::process::exit(1);}
}
