//! SystemProperty.java is a method annotation. GATKConfig::FIELDS stores
//! its presence alongside each getter. A native command reads only the
//! annotated properties, without mutating the process environment.
use crate::gatk_config::{Field, FIELDS};

pub(crate) struct SystemProperty;

impl SystemProperty {
    pub(crate) fn annotated() -> impl Iterator<Item = &'static Field> {
        FIELDS.iter().filter(|field| field.system)
    }
}
