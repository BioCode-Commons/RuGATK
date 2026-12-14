//! Adapt actual Java array handles at the command boundary. A speculative native pass
//! publishes only after every standard covariate and all row/shape checks succeed.
use super::*;
use gatk_rs::{
    base_recalibration_engine::{BaseRecalibrationEngine, CovariateRows, Finalized},
    context_covariate::{ContextCovariate, ContextSize},
    cycle_covariate::{CycleCovariate, CycleLimit, ReadCycle},
    event_type::EventType,
    per_read_covariate_matrix::{MatrixError, MatrixStorage, PerReadCovariateMatrix},
    read_group_covariate::ReadGroupCovariate,
    read_recalibration_info::ReadRecalibrationInfo,
    recal_datum::DatumError,
    recalibration_tables::TableAccess,
    standard_covariate_list::{
        ContextInputs, IndelQualities, QualityInputs, StandardCovariateList, StandardRead,
    },
};
use jni::objects::{JBooleanArray, JByteArray, JDoubleArray, JIntArray};
use std::borrow::Cow;
const ARRAYS: &str = "org/broadinstitute/hellbender/rust/BqsrArrays";
const COV: &str = ty!("utils/recalibration/covariates/Covariate");
const M: &str = ty!("utils/recalibration/covariates/PerReadCovariateMatrix");
const TABLES: &str = ty!("utils/recalibration/RecalibrationTables");
const NEST: &str = ty!("utils/collections/NestedIntegerArray");
struct Fallback;
type Attempt<T> = std::result::Result<T, Fallback>;
impl From<jni::errors::Error> for Fallback {
    fn from(_: jni::errors::Error) -> Self {
        Self
    }
}
impl From<MatrixError> for Fallback {
    fn from(_: MatrixError) -> Self {
        Self
    }
}
impl From<CycleLimit> for Fallback {
    fn from(_: CycleLimit) -> Self {
        Self
    }
}
impl From<Finalized> for Fallback {
    fn from(_: Finalized) -> Self {
        Self
    }
}
impl From<DatumError> for Fallback {
    fn from(_: DatumError) -> Self {
        Self
    }
}

struct Flat {
    n: usize,
    values: Vec<i32>,
}
impl Flat {
    fn pos(&self, e: EventType, offset: i32) -> std::result::Result<usize, MatrixError> {
        if offset < 0 || offset as usize >= self.n {
            return Err(MatrixError::IndexOutOfBounds {
                index: offset,
                length: self.n,
            });
        }
        Ok(4 * (e as usize * self.n + offset as usize))
    }
}
impl MatrixStorage for Flat {
    type Cube = ();
    type Plane = EventType;
    type Row = usize;
    type Error = MatrixError;
    fn allocate(&mut self, _: i32, _: i32) -> std::result::Result<(), MatrixError> {
        Ok(())
    }
    fn plane(&mut self, _: &(), e: EventType) -> std::result::Result<EventType, MatrixError> {
        Ok(e)
    }
    fn row(&mut self, p: &EventType, o: i32) -> std::result::Result<usize, MatrixError> {
        self.pos(*p, o)
    }
    fn write(
        &mut self,
        _: &(),
        e: EventType,
        o: i32,
        i: i32,
        v: i32,
    ) -> std::result::Result<(), MatrixError> {
        let at = self.pos(e, o)?;
        if !(0..4).contains(&i) {
            return Err(MatrixError::IndexOutOfBounds {
                index: i,
                length: 4,
            });
        }
        self.values[at + i as usize] = v;
        Ok(())
    }
}
impl CovariateRows for Flat {
    fn key(&mut self, row: &usize, i: i32) -> std::result::Result<i32, MatrixError> {
        if !(0..4).contains(&i) {
            return Err(MatrixError::IndexOutOfBounds {
                index: i,
                length: 4,
            });
        }
        Ok(self.values[row + i as usize])
    }
}
fn exact(e: &mut JNIEnv, o: &JObject, name: &str) -> Result<bool> {
    if o.is_null() {
        return Ok(false);
    }
    let class = e.get_object_class(o)?;
    let target = e.find_class(name)?;
    e.is_same_object(&class, &target)
}
fn bytes(e: &JNIEnv, a: JObject) -> Result<Vec<u8>> {
    e.convert_byte_array(JByteArray::from(a))
}
fn int_array(e: &JNIEnv, a: &JIntArray) -> Result<Vec<i32>> {
    let mut v = vec![0; e.get_array_length(a)? as usize];
    e.get_int_array_region(a, 0, &mut v)?;
    Ok(v)
}
fn snapshot<'j>(
    e: &mut JNIEnv<'j>,
    m: &JObject,
    n: i32,
    mode: i32,
) -> Attempt<(JObject<'j>, JIntArray<'j>, Flat)> {
    let size = n
        .checked_mul(if mode == 3 { 4 } else { 12 })
        .filter(|v| *v >= 0)
        .ok_or(Fallback)?;
    let cube = e.get_field(m, "covariates", "[[[I")?.l()?;
    let a = e.new_int_array(size)?;
    if !e
        .call_static_method(
            ARRAYS,
            "matrix",
            "([[[II[II)Z",
            &[(&cube).into(), n.into(), (&a).into(), mode.into()],
        )?
        .z()?
    {
        return Err(Fallback);
    }
    let values = int_array(e, &a)?;
    Ok((
        cube,
        a,
        Flat {
            n: n as usize,
            values,
        },
    ))
}
struct Read<'a, 'j> {
    e: &'a mut JNIEnv<'j>,
    r: &'a JObject<'j>,
    header: &'a JObject<'j>,
    group: JObject<'j>,
    low: i8,
}
impl Read<'_, '_> {
    fn integer(&mut self, key: &str) -> Attempt<i32> {
        Ok(self.e.call_method(self.r, key, "()I", &[])?.i()?)
    }
    fn flag(&mut self, key: &str) -> Attempt<bool> {
        Ok(self.e.call_method(self.r, key, "()Z", &[])?.z()?)
    }
    fn indel(&mut self, key: &str) -> Attempt<Vec<u8>> {
        let a = self
            .e
            .call_static_method(
                gatk!("utils/read/ReadUtils"),
                key,
                concat!("(", ty!("utils/read/GATKRead"), ")[B"),
                &[self.r.into()],
            )?
            .l()?;
        Ok(bytes(self.e, a)?)
    }
}
impl StandardRead<i32> for Read<'_, '_> {
    type ContextBases = Vec<u8>;
    type Error = Fallback;
    fn length(&mut self) -> Attempt<i32> {
        self.integer("getLength")
    }
    fn group_identifier(&mut self) -> Attempt<i32> {
        let g = self
            .e
            .call_static_method(
                gatk!("utils/read/ReadUtils"),
                "getSAMReadGroupRecord",
                concat!(
                    "(",
                    ty!("utils/read/GATKRead"),
                    "Lhtsjdk/samtools/SAMFileHeader;)Lhtsjdk/samtools/SAMReadGroupRecord;"
                ),
                &[self.r.into(), self.header.into()],
            )?
            .l()?;
        if g.is_null() {
            return Err(Fallback);
        }
        let key = self
            .e
            .call_static_method(
                gatk!("utils/recalibration/covariates/ReadGroupCovariate"),
                "getReadGroupIdentifier",
                "(Lhtsjdk/samtools/SAMReadGroupRecord;)Ljava/lang/String;",
                &[(&g).into()],
            )?
            .l()?;
        Ok(self
            .e
            .call_method(
                &self.group,
                "keyFromValue",
                "(Ljava/lang/Object;)I",
                &[(&key).into()],
            )?
            .i()?)
    }
    fn quality_inputs(&mut self, indels: bool) -> Attempt<QualityInputs<'_>> {
        let count = self.integer("getBaseQualityCount")?;
        let indels = if indels {
            Some(IndelQualities {
                insertion: Cow::Owned(self.indel("getBaseInsertionQualities")?),
                deletion: Cow::Owned(self.indel("getBaseDeletionQualities")?),
            })
        } else {
            None
        };
        let q = self
            .e
            .call_method(self.r, "getBaseQualitiesNoCopy", "()[B", &[])?
            .l()?;
        Ok(QualityInputs {
            count,
            indels,
            bases: Cow::Owned(bytes(self.e, q)?),
        })
    }
    fn context_inputs(&mut self) -> Attempt<ContextInputs<Vec<u8>>> {
        let original_length = self.length()?;
        let a = self
            .e
            .call_static_method(
                gatk!("utils/recalibration/covariates/ContextCovariate"),
                "getStrandedClippedBytes",
                concat!("(", ty!("utils/read/GATKRead"), "B)[B"),
                &[self.r.into(), self.low.into()],
            )?
            .l()?;
        Ok(ContextInputs {
            original_length,
            stranded_clipped_bases: bytes(self.e, a)?,
        })
    }
    fn context_reverse(&mut self) -> Attempt<bool> {
        self.flag("isReverseStrand")
    }
    fn cycle_inputs(&mut self) -> Attempt<ReadCycle> {
        Ok(ReadCycle {
            length: self.length()?,
            reverse: self.flag("isReverseStrand")?,
            second_in_pair: self.flag("isPaired")? && self.flag("isSecondOfPair")?,
        })
    }
}
#[derive(Clone, Copy, Eq, PartialEq)]
struct ConfigKey {
    group_max: i32,
    mismatch: i32,
    indel: i32,
    max_cycle: i32,
}
thread_local! {
    static LAST_CONFIG:RefCell<Option<(ConfigKey,std::rc::Rc<StandardCovariateList<i32>>)>> = const{RefCell::new(None)};
}
fn config(key: ConfigKey) -> Attempt<std::rc::Rc<StandardCovariateList<i32>>> {
    LAST_CONFIG.with(|slot| {
        let mut slot = slot.borrow_mut();
        if let Some((cached, cfg)) = slot.as_ref() {
            if *cached == key {
                return Ok(cfg.clone());
            }
        }
        let cfg = std::rc::Rc::new(StandardCovariateList {
            read_group: ReadGroupCovariate::new(0..=key.group_max),
            context: ContextCovariate::new(
                ContextSize::new(key.mismatch).ok_or(Fallback)?,
                ContextSize::new(key.indel).ok_or(Fallback)?,
            ),
            cycle: CycleCovariate {
                maximum_cycle_value: key.max_cycle,
            },
        });
        *slot = Some((key, cfg.clone()));
        Ok(cfg)
    })
}

fn populate<'j>(
    e: &mut JNIEnv<'j>,
    s: &JObject,
    r: &JObject<'j>,
    h: &JObject<'j>,
    m: &JObject,
    indels: bool,
) -> Attempt<()> {
    if !exact(e, r, gatk!("utils/read/SAMRecordToGATKReadAdapter"))?
        || !exact(e, h, "htsjdk/samtools/SAMFileHeader")?
    {
        return Err(Fallback);
    }
    let rec = e
        .call_method(
            r,
            "getEncapsulatedSamRecord",
            "()Lhtsjdk/samtools/SAMRecord;",
            &[],
        )?
        .l()?;
    if !exact(e, &rec, "htsjdk/samtools/BAMRecord")?
        && !exact(e, &rec, "htsjdk/samtools/SAMRecord")?
    {
        return Err(Fallback);
    }
    if e.call_method(s, "size", "()I", &[])?.i()? != 4 {
        return Err(Fallback);
    }
    let mut cols = Vec::new();
    for (i, name) in [
        "ReadGroupCovariate",
        "QualityScoreCovariate",
        "ContextCovariate",
        "CycleCovariate",
    ]
    .iter()
    .enumerate()
    {
        let v = e
            .call_method(s, "get", format!("(I){COV}"), &[(i as i32).into()])?
            .l()?;
        if !exact(
            e,
            &v,
            &format!("org/broadinstitute/hellbender/utils/recalibration/covariates/{name}"),
        )? {
            return Err(Fallback);
        }
        cols.push(v);
    }
    let n = e.call_method(r, "getLength", "()I", &[])?.i()?;
    let maximum = e.get_field(&cols[3], "MAXIMUM_CYCLE_VALUE", "I")?.i()?;
    if n > maximum {
        return Err(Fallback);
    }
    let cm = e.get_field(&cols[2], "mismatchesContextSize", "I")?.i()?;
    let ci = e.get_field(&cols[2], "indelsContextSize", "I")?.i()?;
    let low = e.get_field(&cols[2], "lowQualTail", "B")?.b()?;
    let max_group = e
        .call_method(&cols[0], "maximumKeyValue", "()I", &[])?
        .i()?;
    let cfg = config(ConfigKey {
        group_max: max_group,
        mismatch: cm,
        indel: ci,
        max_cycle: maximum,
    })?;
    let (cube, a, mut storage) = snapshot(e, m, n, 0)?;
    let mut matrix = PerReadCovariateMatrix::from_array((), 0);
    cfg.populatePerReadCovariateMatrix(
        &mut Read {
            e,
            r,
            header: h,
            group: cols.remove(0),
            low,
        },
        &mut matrix,
        indels,
        &mut storage,
    )?;
    e.set_int_array_region(&a, 0, &storage.values)?;
    e.call_static_method(
        ARRAYS,
        "matrix",
        "([[[II[II)Z",
        &[(&cube).into(), n.into(), (&a).into(), 1.into()],
    )?;
    e.set_field(
        m,
        "currentCovariateIndex",
        "I",
        matrix.current_covariate_index().into(),
    )?;
    Ok(())
}
// Before publishing, a guarded pass may request the original method body. Existing
// Java exceptions must be recreated on that path to preserve frames and partial changes.
fn gate(e: &mut JNIEnv, result: Attempt<()>) -> jboolean {
    if result.is_ok() {
        return 1;
    }
    if let Ok(ex) = e.exception_occurred() {
        if !ex.is_null()
            && e.exception_clear().is_ok()
            && e.is_instance_of(&ex, "java/lang/Error").unwrap_or(true)
        {
            let _ = e.throw(ex);
        }
    }
    0
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_tryPopulate<'j>(
    mut e: JNIEnv<'j>,
    _: JClass,
    s: JObject<'j>,
    r: JObject<'j>,
    h: JObject<'j>,
    m: JObject<'j>,
    indel: jboolean,
) -> jboolean {
    let a = populate(&mut e, &s, &r, &h, &m, indel != 0);
    gate(&mut e, a)
}
struct Updates {
    dims: Vec<Vec<i32>>,
    ops: Vec<i32>,
    errors: Vec<f64>,
}
impl TableAccess for Updates {
    type Table = usize;
    type Error = Fallback;
    fn getQualityScoreTable(&self) -> usize {
        1
    }
    fn getTable(&self, i: i32) -> Attempt<usize> {
        if (i as usize) < self.dims.len() {
            Ok(i as usize)
        } else {
            Err(Fallback)
        }
    }
    fn update(&mut self, t: usize, k: &[i32], q: i8, error: f64) -> Attempt<()> {
        let d = &self.dims[t];
        if q < 0
            || error < 0.0
            || k.len() != d.len()
            || k.iter().zip(d).any(|(i, len)| *i < 0 || *i >= *len)
        {
            return Err(Fallback);
        }
        let (c, event) = if k.len() == 3 {
            (-1, k[2])
        } else {
            (k[2], k[3])
        };
        self.ops
            .extend([t as i32, k[0], k[1], c, event, i32::from(q)]);
        self.errors.push(error);
        Ok(())
    }
}
fn field_bytes(e: &mut JNIEnv, info: &JObject, name: &str) -> Attempt<Option<Vec<u8>>> {
    let a = e.get_field(info, name, "[B")?.l()?;
    if a.is_null() {
        Ok(None)
    } else {
        Ok(Some(bytes(e, a)?))
    }
}
fn field_errors(e: &mut JNIEnv, info: &JObject, name: &str) -> Attempt<Vec<f64>> {
    let a = JDoubleArray::from(e.get_field(info, name, "[D")?.l()?);
    let mut v = vec![0.; e.get_array_length(&a)? as usize];
    e.get_double_array_region(&a, 0, &mut v)?;
    Ok(v)
}
fn prepare_update<'j>(
    e: &mut JNIEnv<'j>,
    engine: &JObject,
    info: &JObject,
) -> Attempt<(JObject<'j>, JIntArray<'j>, JDoubleArray<'j>)> {
    if e.get_field(engine, "finalized", "Z")?.z()? || info.is_null() {
        return Err(Fallback);
    }
    let r = e
        .call_method(
            info,
            "getRead",
            concat!("()", ty!("utils/read/GATKRead")),
            &[],
        )?
        .l()?;
    if !exact(e, &r, gatk!("utils/read/SAMRecordToGATKReadAdapter"))? {
        return Err(Fallback);
    }
    let m = e
        .call_method(info, "getCovariatesValues", format!("(){M}"), &[])?
        .l()?;
    let tables = e.get_field(engine, "recalTables", TABLES)?.l()?;
    if e.call_method(&tables, "numTables", "()I", &[])?.i()? != 4 {
        return Err(Fallback);
    }
    let cv = e
        .get_field(
            engine,
            "covariates",
            ty!("utils/recalibration/covariates/StandardCovariateList"),
        )?
        .l()?;
    if e.call_method(cv, "size", "()I", &[])?.i()? != 4 {
        return Err(Fallback);
    }
    let n = e.call_method(r, "getLength", "()I", &[])?.i()?;
    let field = e
        .get_field(
            engine,
            "cachedEventTypes",
            concat!("[", ty!("utils/recalibration/EventType")),
        )?
        .l()?;
    let array = JObjectArray::from(field);
    let mut events = Vec::new();
    for i in 0..e.get_array_length(&array)? {
        let o = e.get_object_array_element(&array, i)?;
        let j = e.call_method(o, "ordinal", "()I", &[])?.i()?;
        events.push(EventType::eventFrom(j).map_err(|_| Fallback)?);
    }
    let substitutions_only = events.as_slice() == [EventType::BASE_SUBSTITUTION];
    let (_, _, mut storage) = snapshot(e, &m, n, if substitutions_only { 3 } else { 2 })?;
    let q = field_bytes(e, info, "baseQuals")?.ok_or(Fallback)?;
    let x = field_errors(e, info, "snpErrors")?;
    let (iq, dq, y, z) = if substitutions_only {
        (None, None, Vec::new(), Vec::new())
    } else {
        (
            field_bytes(e, info, "insertionQuals")?,
            field_bytes(e, info, "deletionQuals")?,
            field_errors(e, info, "insertionErrors")?,
            field_errors(e, info, "deletionErrors")?,
        )
    };
    let flags = JBooleanArray::from(e.get_field(info, "skips", "[Z")?.l()?);
    let mut bools = vec![0; e.get_array_length(&flags)? as usize];
    e.get_boolean_array_region(&flags, 0, &mut bools)?;
    let skips: Vec<_> = bools.into_iter().map(|k| k != 0).collect();
    let inputs = ReadRecalibrationInfo {
        baseQuals: &q,
        insertionQuals: iq.as_deref(),
        deletionQuals: dq.as_deref(),
        errors: [&x, &y, &z],
        skips: &skips,
    };
    let mut dims = Vec::new();
    for i in 0..4 {
        let t = e
            .call_method(&tables, "getTable", format!("(I){NEST}"), &[i.into()])?
            .l()?;
        let a = JIntArray::from(e.call_method(t, "getDimensions", "()[I", &[])?.l()?);
        dims.push(int_array(e, &a)?);
    }
    let mut updates = Updates {
        dims,
        ops: vec![],
        errors: vec![],
    };
    BaseRecalibrationEngine {
        finalized: false,
        recalTables: &mut updates,
        nCovariates: 4,
        cachedEventTypes: &events,
    }
    .updateRecalTablesForRead(
        n,
        &inputs,
        &PerReadCovariateMatrix::from_array((), 0),
        &mut storage,
    )?;
    let ops = e.new_int_array(i32::try_from(updates.ops.len()).map_err(|_| Fallback)?)?;
    e.set_int_array_region(&ops, 0, &updates.ops)?;
    let errors = e.new_double_array(i32::try_from(updates.errors.len()).map_err(|_| Fallback)?)?;
    e.set_double_array_region(&errors, 0, &updates.errors)?;
    Ok((tables, ops, errors))
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_tryUpdate(
    mut e: JNIEnv,
    _: JClass,
    engine: JObject,
    info: JObject,
) -> jboolean {
    let (tables, ops, errors) = match prepare_update(&mut e, &engine, &info) {
        Ok(v) => v,
        Err(f) => return gate(&mut e, Err(f)),
    };
    // The first mutation is inside replay. A failure there leaves the partially updated
    // original Java tables visible and propagates once.
    let result = e
        .call_static_method(
            ARRAYS,
            "replay",
            concat!(
                "(",
                ty!("utils/recalibration/RecalibrationTables"),
                "[I[D)V"
            ),
            &[(&tables).into(), (&ops).into(), (&errors).into()],
        )
        .map(|_| ());
    finish(&mut e, result);
    1
}
