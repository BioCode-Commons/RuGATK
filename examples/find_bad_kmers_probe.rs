use gatk_rs::{find_bad_genomic_kmers_spark as tool,sv_reference_utils::ReferenceBasesRDD,sv_kmer::SVKmer};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let result = (|| -> Result<(),String> {
        let k:i32=args[2].parse().map_err(|e|format!("{e}"))?;
        let dust:i32=args[3].parse().map_err(|e|format!("{e}"))?;
        let kmers=if args[1]=="fasta" {tool::processFasta(k,dust,&args[4]).map_err(|e|e.to_string())?}
        else {
            let partitions:usize=args[4].parse().map_err(|e|format!("{e}"))?;
            let max:i32=args[5].parse().map_err(|e|format!("{e}"))?;
            let data=std::fs::read_to_string(&args[6]).map_err(|e|e.to_string())?;
            let records=data.lines().map(|s|s.as_bytes().to_vec()).collect();
            tool::collectUbiquitousKmersInReference(k,dust,max,&ReferenceBasesRDD{records,partitions}).map_err(|e|e.to_string())?
        };
        for kmer in kmers {println!("{}",kmer.toString(k));}Ok(())
    })();
    if let Err(e)=result {eprintln!("{e}");std::process::exit(1);}
}
