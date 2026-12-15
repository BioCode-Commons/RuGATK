//! The target of an allele permutation is itself an ordered allele list.
use crate::{allele_list::AlleleList, permutation::Permutation};
use jni::objects::GlobalRef;
pub trait AlleleListPermutation: Permutation<GlobalRef> + AlleleList {}
