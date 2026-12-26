#![allow(non_snake_case)]
use crate::{artifact_state::ArtifactState, f1r2_filter_constants::NUM_STATES};
#[cfg(feature="htsjdk-jni")]
use crate::{reference_types::HtsResult, table_reader::DataRow};
#[cfg(feature="htsjdk-jni")]
use jni::{objects::JString, JNIEnv};

#[cfg(feature="htsjdk-jni")]
pub(crate) const READER: &str =
    "org.broadinstitute.hellbender.tools.walkers.readorientation.ArtifactPrior$ArtifactPriorTableReader";
#[cfg(feature="htsjdk-jni")]
fn record_site(line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(READER, "createRecord", "ArtifactPrior.java", line)
}

#[derive(Clone)]
pub struct ArtifactPrior {
    pub referenceContext: String,
    pub pi: [f64; NUM_STATES],
    pub numExamples: i32,
    pub numAltExamples: i32,
}

/// The state-specific Java overload. Keep the existing zero-argument getPi API.
pub trait StatePrior {
    fn getPi(&self, state: ArtifactState) -> f64;
}

impl StatePrior for ArtifactPrior {
    fn getPi(&self, state: ArtifactState) -> f64 {
        self.getPi()[state.ordinal()]
    }
}

#[cfg(feature="htsjdk-jni")]
pub(crate) fn reverseComplement(env: &mut JNIEnv, bases: &str) -> HtsResult<String> {
    let arg = env.new_string(bases)?;
    let s: JString = env
        .call_static_method(
            "htsjdk/samtools/util/SequenceUtil",
            "reverseComplement",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&arg).into()],
        )?
        .l()?
        .into();
    let result = env.get_string(&s)?.into();
    Ok(result)
}
#[cfg(feature="htsjdk-jni")]
impl ArtifactPrior {
    pub fn getReverseComplement(&self, env: &mut JNIEnv) -> HtsResult<Self> {
        let mut pi = [0.; NUM_STATES];
        let referenceContext = self.getRCContext(env)?;
        for state in ArtifactState::getStates() {
            let probability = StatePrior::getPi(self, state.getRevCompState());
            ArtifactState::setStatePrior(&mut pi, probability, state);
        }
        Ok(Self {
            referenceContext,
            pi,
            numExamples: self.numExamples,
            numAltExamples: self.numAltExamples,
        })
    }
    pub(crate) fn createRecord(env: &mut JNIEnv, row: DataRow) -> HtsResult<Self> {
        let column = |name, line| {
            row.get_enum(name)
                .map_err(|e| e.at_runtime(&[record_site(line), record_site(98)]))
        };
        use ArtifactPriorTableColumn as Column;
        let referenceContext = column(Column::CONTEXT.toString(), 105)?.to_owned();
        let mut pi = [0.; NUM_STATES];
        for (key, state) in Column::getArtifactStateColumns() {
            let value = env.auto_local(env.new_string(column(key.toString(), 108)?)?);
            let probability = env
                .call_static_method(
                    "java/lang/Double",
                    "parseDouble",
                    "(Ljava/lang/String;)D",
                    &[(&*value).into()],
                )?
                .d()?;
            ArtifactState::setStatePrior(&mut pi, probability, state);
        }
        let mut count = |key: &'static str, line| -> HtsResult<i32> {
            let value = env.new_string(column(key, line)?)?;
            Ok(env
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&value).into()],
                )?
                .i()?)
        };
        Ok(Self {
            referenceContext,
            pi,
            numExamples: count(Column::N.toString(), 111)?,
            numAltExamples: count(Column::N_ALT.toString(), 112)?,
        })
    }
}

impl ArtifactPrior {
    pub fn new(
        referenceContext: String,
        pi: [f64; NUM_STATES],
        numExamples: i32,
        numAltExamples: i32,
    ) -> Self {
        Self {
            referenceContext,
            pi,
            numExamples,
            numAltExamples,
        }
    }
    pub fn getPi(&self) -> &[f64; NUM_STATES] {
        &self.pi
    }
    pub fn getReferenceContext(&self) -> &str {
        &self.referenceContext
    }
    pub fn getNumExamples(&self) -> i32 {
        self.numExamples
    }
    pub fn getNumAltExamples(&self) -> i32 {
        self.numAltExamples
    }
    #[cfg(feature="htsjdk-jni")]
    pub fn getRCContext(&self, env: &mut JNIEnv) -> HtsResult<String> {
        reverseComplement(env, &self.referenceContext)
    }
}

#[cfg(feature="htsjdk-jni")]
#[derive(Clone, Copy)]
struct ArtifactPriorTableColumn(usize);

#[cfg(feature="htsjdk-jni")]
impl ArtifactPriorTableColumn {
    const CONTEXT: Self = Self(0);
    const REV_COMP: Self = Self(1);
    const N: Self = Self(2 + NUM_STATES);
    const N_ALT: Self = Self(3 + NUM_STATES);

    fn toString(self) -> &'static str {
        COLUMNS[self.0]
    }

    fn getState(self) -> Option<ArtifactState> {
        // The twelve state columns follow the two context columns in enum order.
        ArtifactState::STATES.get(self.0.checked_sub(2)?).copied()
    }

    fn getArtifactStateColumns() -> impl Iterator<Item = (Self, ArtifactState)> {
        (0..COLUMNS.len())
            .map(Self)
            .filter_map(|column| column.getState().map(|state| (column, state)))
    }
}

pub(crate) const COLUMNS: &[&str; NUM_STATES + 4] = &[
    "context",
    "rev_comp",
    "f1r2_a",
    "f1r2_c",
    "f1r2_g",
    "f1r2_t",
    "f2r1_a",
    "f2r1_c",
    "f2r1_g",
    "f2r1_t",
    "hom_ref",
    "germline_het",
    "somatic_het",
    "hom_var",
    "num_examples",
    "num_alt_examples",
];
#[cfg(feature="htsjdk-jni")]
impl ArtifactPrior {
    pub(crate) fn composeLine(
        &self,
        env: &mut JNIEnv,
        line: &mut crate::data_line::DataLine,
    ) -> HtsResult<()> {
        use ArtifactPriorTableColumn as Column;
        line.set(Column::CONTEXT.toString(), self.getReferenceContext().to_owned())?;
        line.set(Column::REV_COMP.toString(), self.getRCContext(env)?)?;
        for (column, state) in Column::getArtifactStateColumns() {
            line.set_double(env, column.toString(), StatePrior::getPi(self, state))?;
        }
        line.set_long(Column::N.toString(), self.getNumExamples().into())?;
        line.set_long(Column::N_ALT.toString(), self.getNumAltExamples().into())
    }
}
