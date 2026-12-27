//! The target of an allele permutation is itself an ordered allele list.
use crate::allele_list::AlleleRef;
use crate::{allele_list::AlleleList, permutation::Permutation};
pub trait AlleleListPermutation: Permutation<AlleleRef> + AlleleList {}
