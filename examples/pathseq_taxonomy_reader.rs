use gatk_rs::{ps_taxonomy_database::PSTaxonomyDatabase,ps_tree::PSTree};
fn main() {
 let args:Vec<String>=std::env::args().collect();
 if args[1]=="roundtrip" { let mut input=std::fs::File::open(&args[2]).unwrap(); let db=PSTaxonomyDatabase::deserialize(&mut input).unwrap(); let mut output=std::fs::File::create(&args[3]).unwrap(); db.serialize(&mut output).unwrap(); }
 else {for check in [false,true] { let mut tree=PSTree::new(1); for k in (0..25).rev(){tree.addNode(1000+k,Some("node"),1000+(k+1)%25,0,Some("species")).unwrap();} if check {println!("{}",tree.checkStructure().unwrap_err().1);} else {println!("{:?}",tree.removeUnreachableNodes().unwrap());} }}
}