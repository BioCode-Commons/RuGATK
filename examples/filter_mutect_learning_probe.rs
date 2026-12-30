//! Acceptance-only four-pass orchestration over the production filter list.
use gatk_rs::{failure::Failure, m2_filters_argument_collection::M2FiltersArgumentCollection,
    mutect2_filtering_engine_native::{buildFiltersList, FilteringPasses, Mutect2FilteringEngine},
    reference_context_native::ReferenceContext, somatic_clustering_model::SomaticClusteringModel,
    threshold_calculator_native::{Strategy, ThresholdCalculator}};
use ruhtsjdk::htsjdk::variant::vcf::{VCFEncoder, VCFFileReader, VCFReader};
use std::{cell::RefCell, io::Write, path::Path};

fn main() {
    let args=std::env::args().collect::<Vec<_>>();
    let result=(|| -> Result<(),Failure> {
        let io=|e:std::io::Error|Failure(3,e.to_string());
        let mut options=M2FiltersArgumentCollection::default();
        options.mitochondria=args[4]=="mitochondria";
        options.microbial=args[4]=="microbial";
        options.thresholdStrategy=match args[5].as_str() {
            "CONSTANT"=>Strategy::CONSTANT,
            "FALSE_DISCOVERY_RATE"=>Strategy::FALSE_DISCOVERY_RATE,
            "OPTIMAL_F_SCORE"=>Strategy::OPTIMAL_F_SCORE,
            _=>return Err(Failure(3,"Invalid probe strategy".into())),
        };
        if let Some(raw)=args.get(7) {options.initialPosteriorThreshold=raw.parse::<f64>().map_err(|e|Failure(3,e.to_string()))?;}
        let mut first=VCFFileReader::withRequirement(&args[1],false).map_err(io)?;
        let header=first.getFileHeader().clone();first.close().map_err(io)?;
        let engine=Mutect2FilteringEngine::fromHeader(&header);
        let model=RefCell::new(SomaticClusteringModel::withStats(options.getLogSnvPrior(),
            options.getLogIndelPrior(),options.initialLogPriorOfVariantVersusArtifact,Path::new(&args[2]))?);
        let mut reference=ReferenceContext::new(&args[3])?;
        let filters=buildFiltersList(&mut options,&engine,&model,&mut reference,|_| {
            Err(Failure(3,"This acceptance probe does not supply orientation archives".into()))
        })?;
        let threshold=ThresholdCalculator::new(options.thresholdStrategy,options.initialPosteriorThreshold,
            options.maxFalsePositiveRate,options.fScoreBeta);
        let mut passes=FilteringPasses::new(&engine,&model,&filters,threshold);
        let encoder=VCFEncoder::new(header,true,true);
        let mut output=std::fs::File::create(format!("{}.records.vcf",args[6])).map_err(io)?;
        let mut trace=std::fs::File::create(format!("{}.passes.tsv",args[6])).map_err(io)?;
        for pass in 0..4 {
            let mut reader=VCFFileReader::withRequirement(&args[1],false).map_err(io)?;
            {
                let mut records=reader.iterator().map_err(io)?;
                for result in &mut records {
                    let vc=result.map_err(io)?;
                    if pass<3 {passes.accumulateData(&vc)?;}
                    else {
                        let filtered=passes.applyFiltersAndAccumulateOutputStats(&vc)?;
                        writeln!(output,"{}",encoder.encode(&filtered).map_err(|e|Failure(3,e.to_string()))?).map_err(io)?;
                    }
                }
            }
            reader.close().map_err(io)?;
            if pass<2 {passes.learnParameters()?;}
            else if pass==2 {passes.learnThreshold()?;}
            else {passes.writeFilteringStats(Path::new(&format!("{}.stats.tsv",args[6])))?;}
            writeln!(trace,"{pass}\t{:016x}",passes.getThreshold().to_bits()).map_err(io)?;
        }
        Ok(())
    })();
    if let Err(error)=result {eprintln!("PROBE_FAILURE_STATUS {}",error.0);eprintln!("{error}");std::process::exit(1);}
}
