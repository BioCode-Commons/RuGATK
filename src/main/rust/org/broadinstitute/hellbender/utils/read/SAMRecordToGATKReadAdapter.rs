//! GATK read accessors for SAMRecord. HTSJDK owns SAM/BAM/CRAM decoding and Java arrays.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::sys::jvalue;
use jni::{
    objects::{GlobalRef, JByteArray, JMethodID, JObject},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
const SAM: &str = "htsjdk/samtools/SAMRecord";
const CIGAR: &str = "htsjdk/samtools/Cigar";
/// Typed zero-argument Java method handles. A SAMRecord and its defining class remain live throughout iteration.
#[derive(Copy, Clone)]
struct IntMethod(JMethodID);
impl IntMethod {
    fn load(env: &mut JNIEnv, class: &str, name: &str) -> HtsResult<Self> {
        Ok(Self(env.get_method_id(class, name, "()I")?))
    }
    fn call(self, env: &mut JNIEnv, obj: &JObject) -> HtsResult<i32> {
        // SAFETY: load resolves exactly ()I, and callers supply instances of the declaring class.
        Ok(unsafe {
            env.call_method_unchecked(obj, self.0, ReturnType::Primitive(Primitive::Int), &[])
        }?
        .i()?)
    }
}
#[derive(Copy, Clone)]
struct ObjMethod(JMethodID);
impl ObjMethod {
    fn load(env: &mut JNIEnv, name: &str, kind: &str) -> HtsResult<Self> {
        Ok(Self(env.get_method_id(SAM, name, format!("(){kind}"))?))
    }
    fn call<'j>(self, env: &mut JNIEnv<'j>, obj: &JObject) -> HtsResult<JObject<'j>> {
        // SAFETY: load resolves a zero-argument object method on SAMRecord; obj is yielded by SamReader.
        Ok(unsafe { env.call_method_unchecked(obj, self.0, ReturnType::Object, &[]) }?.l()?)
    }
}
pub(crate) struct Methods {
    flags: IntMethod,
    mapq: IntMethod,
    start: IntMethod,
    end: IntMethod,
    mate_start: IntMethod,
    tlen: IntMethod,
    reference: ObjMethod,
    mate_reference: ObjMethod,
    bases: ObjMethod,
    quals: ObjMethod,
    cigar: ObjMethod,
    ref_index: ObjMethod,
    cigar_len: IntMethod,
    int_value: IntMethod,
    equals: JMethodID,
    rg: JMethodID,
    contains: JMethodID,
    no_ref: GlobalRef,
    n: GlobalRef,
    string_class: GlobalRef,
}
impl Methods {
    pub(crate) fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let no_ref = env.new_string("*")?;
        let n = env
            .get_static_field(
                "htsjdk/samtools/CigarOperator",
                "N",
                "Lhtsjdk/samtools/CigarOperator;",
            )?
            .l()?;
        let string_class = env.find_class("java/lang/String")?;
        Ok(Self {
            flags: IntMethod::load(env, SAM, "getFlags")?,
            mapq: IntMethod::load(env, SAM, "getMappingQuality")?,
            start: IntMethod::load(env, SAM, "getAlignmentStart")?,
            end: IntMethod::load(env, SAM, "getAlignmentEnd")?,
            mate_start: IntMethod::load(env, SAM, "getMateAlignmentStart")?,
            tlen: IntMethod::load(env, SAM, "getInferredInsertSize")?,
            reference: ObjMethod::load(env, "getReferenceName", "Ljava/lang/String;")?,
            mate_reference: ObjMethod::load(env, "getMateReferenceName", "Ljava/lang/String;")?,
            bases: ObjMethod::load(env, "getReadBases", "[B")?,
            quals: ObjMethod::load(env, "getBaseQualities", "[B")?,
            cigar: ObjMethod::load(env, "getCigar", "Lhtsjdk/samtools/Cigar;")?,
            ref_index: ObjMethod::load(env, "getReferenceIndex", "Ljava/lang/Integer;")?,
            cigar_len: IntMethod::load(env, CIGAR, "getReadLength")?,
            int_value: IntMethod::load(env, "java/lang/Integer", "intValue")?,
            equals: env.get_method_id("java/lang/String", "equals", "(Ljava/lang/Object;)Z")?,
            rg: env.get_method_id(SAM, "getAttribute", "(S)Ljava/lang/Object;")?,
            contains: env.get_method_id(
                CIGAR,
                "containsOperator",
                "(Lhtsjdk/samtools/CigarOperator;)Z",
            )?,
            no_ref: env.new_global_ref(no_ref)?,
            n: env.new_global_ref(n)?,
            string_class: env.new_global_ref(string_class)?,
        })
    }
}
pub(crate) struct ReadData<'a, 'j> {
    pub env: &'a mut JNIEnv<'j>,
    methods: &'a Methods,
    obj: JObject<'j>,
    flags: i32,
    mapped: Option<bool>,
    length: Option<usize>,
    start: Option<i32>,
    reference: Option<JObject<'j>>,
    mate_reference: Option<JObject<'j>>,
    cigar: Option<JObject<'j>>,
}
impl<'a, 'j> ReadData<'a, 'j> {
    pub(crate) fn new(
        env: &'a mut JNIEnv<'j>,
        methods: &'a Methods,
        obj: JObject<'j>,
    ) -> HtsResult<Self> {
        let flags = methods.flags.call(env, &obj)?;
        Ok(Self {
            env,
            methods,
            obj,
            flags,
            mapped: None,
            length: None,
            start: None,
            reference: None,
            mate_reference: None,
            cigar: None,
        })
    }
    pub(crate) fn flags(&self) -> i32 {
        self.flags
    }
    pub(crate) fn getStart(&mut self) -> HtsResult<i32> {
        if let Some(start) = self.start {
            return Ok(start);
        }
        let start = self.methods.start.call(self.env, &self.obj)?;
        self.start = Some(start);
        Ok(start)
    }
    pub(crate) fn getEnd(&mut self) -> HtsResult<i32> {
        self.methods.end.call(self.env, &self.obj)
    }
    pub(crate) fn getMappingQuality(&mut self) -> HtsResult<u8> {
        Ok(self.methods.mapq.call(self.env, &self.obj)? as u8)
    }
    pub(crate) fn getFragmentLength(&mut self) -> HtsResult<i32> {
        self.methods.tlen.call(self.env, &self.obj)
    }
    fn namesEqual(
        env: &mut JNIEnv,
        equals: JMethodID,
        first: &JObject,
        second: &JObject,
    ) -> HtsResult<bool> {
        // SAFETY: both names are HTSJDK Strings. equals is String.equals(Object):boolean.
        Ok(unsafe {
            env.call_method_unchecked(
                first,
                equals,
                ReturnType::Primitive(Primitive::Boolean),
                &[jvalue { l: second.as_raw() }],
            )
        }?
        .z()?)
    }
    fn hasReference(&mut self, mate: bool) -> HtsResult<bool> {
        let (slot, get) = if mate {
            (&mut self.mate_reference, self.methods.mate_reference)
        } else {
            (&mut self.reference, self.methods.reference)
        };
        if slot.is_none() {
            *slot = Some(get.call(self.env, &self.obj)?)
        }
        let name = slot.as_ref().expect("name returned by record");
        Ok(!name.is_null()
            && !Self::namesEqual(
                self.env,
                self.methods.equals,
                name,
                self.methods.no_ref.as_obj(),
            )?)
    }
    pub(crate) fn mapped(&mut self) -> HtsResult<bool> {
        if let Some(v) = self.mapped {
            return Ok(v);
        }
        let v = self.flags & 4 == 0 && self.hasReference(false)? && self.getStart()? != 0;
        self.mapped = Some(v);
        Ok(v)
    }
    pub(crate) fn mate_mapped(&mut self) -> HtsResult<bool> {
        Ok(self.flags & 8 == 0
            && self.hasReference(true)?
            && self.methods.mate_start.call(self.env, &self.obj)? != 0)
    }
    pub(crate) fn sameContig(&mut self) -> HtsResult<bool> {
        // FlagStat requests contigs only after mapped() and mate_mapped() have both succeeded.
        let r = self.reference.as_ref().expect("mapped read contig");
        let m = self.mate_reference.as_ref().expect("mapped mate contig");
        Ok(
            self.env.is_same_object(r, m)?
                || Self::namesEqual(self.env, self.methods.equals, r, m)?,
        )
    }
    pub(crate) fn getReferenceIndex(&mut self) -> HtsResult<i32> {
        let x = self.methods.ref_index.call(self.env, &self.obj)?;
        if x.is_null() {
            return Ok(-1);
        }
        self.methods.int_value.call(self.env, &x)
    }
    fn arrayLength(&mut self, get: ObjMethod) -> HtsResult<usize> {
        let obj = get.call(self.env, &self.obj)?;
        if obj.is_null() {
            return Ok(0);
        }
        Ok(self.env.get_array_length(&JByteArray::from(obj))? as usize)
    }
    pub(crate) fn getLength(&mut self) -> HtsResult<usize> {
        if let Some(v) = self.length {
            return Ok(v);
        }
        let v = self.arrayLength(self.methods.bases)?;
        self.length = Some(v);
        Ok(v)
    }
    pub(crate) fn getBaseQualityCount(&mut self) -> HtsResult<usize> {
        self.arrayLength(self.methods.quals)
    }
    pub(crate) fn hasReadGroup(&mut self) -> HtsResult<bool> {
        // SAMTag.makeBinaryTag("RG") packs the first character in the low byte.
        const RG: i16 = i16::from_le_bytes(*b"RG");
        // SAFETY: rg is SAMRecord.getAttribute(short), resolved as returning Object.
        let g = unsafe {
            self.env.call_method_unchecked(
                &self.obj,
                self.methods.rg,
                ReturnType::Object,
                &[jvalue { s: RG }],
            )
        }?
        .l()?;
        if g.is_null() {
            return Ok(false);
        }
        let class: &jni::objects::JClass = self.methods.string_class.as_obj().into();
        if !self.env.is_instance_of(&g, class)? {
            return Err(Failure(3, "non-string RG tag".into()));
        }
        Ok(true)
    }
    pub(crate) fn cigarReadLength(&mut self) -> HtsResult<i32> {
        if self.cigar.is_none() {
            self.cigar = Some(self.methods.cigar.call(self.env, &self.obj)?)
        }
        let cigar = self.cigar.as_ref().expect("record CIGAR");
        self.methods.cigar_len.call(self.env, cigar)
    }
    pub(crate) fn cigarContainsNOperator(&mut self) -> HtsResult<bool> {
        if self.cigar.is_none() {
            self.cigar = Some(self.methods.cigar.call(self.env, &self.obj)?)
        }
        let cigar = self.cigar.as_ref().expect("record CIGAR");
        // SAFETY: containsOperator is resolved on Cigar with a CigarOperator argument and boolean return.
        Ok(unsafe {
            self.env.call_method_unchecked(
                cigar,
                self.methods.contains,
                ReturnType::Primitive(Primitive::Boolean),
                &[jvalue {
                    l: self.methods.n.as_obj().as_raw(),
                }],
            )
        }?
        .z()?)
    }
}
