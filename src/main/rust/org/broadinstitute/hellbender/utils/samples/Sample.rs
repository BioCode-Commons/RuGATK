//! Pedigree fields used by the family genotype calculation.
#![allow(non_snake_case)]
use super::{Affection, Sex};
use crate::{failure::HtsResult, variant_walker::native::user};

#[derive(Clone, Eq, PartialEq)]
pub(crate) struct Sample {
    pub id: String,
    pub familyID: Option<String>,
    pub paternalID: Option<String>,
    pub maternalID: Option<String>,
    pub sex: Sex,
    pub affection: Affection,
}

impl Sample {
    pub fn mergeSamples(&mut self, other: Sample) -> HtsResult<()> {
        fn mergeValues<T: PartialEq + std::fmt::Display>(
            id: &str, field: &str, initial: &mut Option<T>, incoming: Option<T>,
        ) -> HtsResult<()> {
            if let Some(value) = incoming {
                match initial {
                    None => *initial = Some(value),
                    Some(old) if *old != value => return Err(user(format!(
                        "Inconsistent values detected for {id} for field {field} value1 {old} value2 {value}"
                    ))),
                    Some(_) => {}
                }
            }
            Ok(())
        }
        mergeValues(&self.id, "FamilyID", &mut self.familyID, other.familyID)?;
        mergeValues(&self.id, "PaternalID", &mut self.paternalID, other.paternalID)?;
        mergeValues(&self.id, "MaterialID", &mut self.maternalID, other.maternalID)?;
        if self.sex == Sex::UNKNOWN { self.sex = other.sex; }
        else if other.sex != Sex::UNKNOWN && self.sex != other.sex {
            return Err(user(format!("Inconsistent values detected for {} for field Gender value1 {:?} value2 {:?}", self.id, self.sex, other.sex)));
        }
        if self.affection == Affection::UNKNOWN { self.affection = other.affection; }
        else if other.affection != Affection::UNKNOWN && self.affection != other.affection {
            return Err(user(format!("Inconsistent values detected for {} for field Affection value1 {:?} value2 {:?}", self.id, self.affection, other.affection)));
        }
        Ok(())
    }
}
