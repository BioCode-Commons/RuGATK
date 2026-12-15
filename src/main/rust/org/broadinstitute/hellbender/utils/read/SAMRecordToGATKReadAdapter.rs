//! GATK read accessors for SAMRecord. HTSJDK owns SAM/BAM/CRAM decoding and Java arrays.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::sys::jvalue;
use jni::{
    objects::{GlobalRef, JByteArray, JMethodID, JObject},
    JNIEnv,
};
const SAM: &str = "htsjdk/samtools/SAMRecord";
const CIGAR: &str = "htsjdk/samtools/Cigar";
// Use JNI's typed entry points for the fixed public signatures in the record loop.
// Preserve virtual dispatch and check every call before consuming its result.
///
/// # Safety
/// The receiver and arguments must match the resolved object-returning method.
#[inline]
pub(crate) unsafe fn callObject<'j>(
    env: &mut JNIEnv<'j>, obj: &JObject, method: JMethodID, args: &[jvalue],
) -> jni::errors::Result<JObject<'j>> {
    let jni = env.get_native_interface();
    let call = unsafe { (**jni).CallObjectMethodA }.ok_or(jni::errors::Error::NullPtr("CallObjectMethodA"))?;
    let value = unsafe { call(jni, obj.as_raw(), method.into_raw(), args.as_ptr()) };
    if env.exception_check()? {
        return Err(jni::errors::Error::JavaException);
    }
    // SAFETY: JNI returns a new local reference or null.
    Ok(unsafe { JObject::from_raw(value) })
}

/// # Safety
/// The receiver and arguments must match the resolved boolean-returning method.
#[inline]
pub(crate) unsafe fn callBoolean(
    env: &mut JNIEnv, obj: &JObject, method: JMethodID, args: &[jvalue],
) -> jni::errors::Result<bool> {
    let jni = env.get_native_interface();
    let call = unsafe { (**jni).CallBooleanMethodA }.ok_or(jni::errors::Error::NullPtr("CallBooleanMethodA"))?;
    let value = unsafe { call(jni, obj.as_raw(), method.into_raw(), args.as_ptr()) };
    if env.exception_check()? {
        return Err(jni::errors::Error::JavaException);
    }
    Ok(value != jni::sys::JNI_FALSE)
}

/// Typed zero-argument Java method handles. A SAMRecord and its defining class remain live throughout iteration.
#[derive(Copy, Clone)]
struct IntMethod(JMethodID);
impl IntMethod {
    fn load(env: &mut JNIEnv, class: &str, name: &str) -> HtsResult<Self> {
        Ok(Self(env.get_method_id(class, name, "()I")?))
    }
    fn call(self, env: &mut JNIEnv, obj: &JObject) -> HtsResult<i32> {
        // SAFETY: load resolves exactly ()I, and callers supply instances of the declaring class.
        let jni = env.get_native_interface();
        let value = unsafe {
            let call = (**jni).CallIntMethodA.ok_or(jni::errors::Error::NullPtr("CallIntMethodA"))?;
            call(jni, obj.as_raw(), self.0.into_raw(), std::ptr::null())
        };
        if env.exception_check()? {
            return Err(jni::errors::Error::JavaException.into());
        }
        Ok(value)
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
        Ok(unsafe { callObject(env, obj, self.0, &[]) }?)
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
    optical_tag: std::cell::OnceCell<(JMethodID, GlobalRef)>,
    contains: JMethodID,
    n: GlobalRef,
    string_class: GlobalRef,
}
impl Methods {
    pub(crate) fn new(env: &mut JNIEnv) -> HtsResult<Self> {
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
            optical_tag: std::cell::OnceCell::new(),
            rg: env.get_method_id(SAM, "getAttribute", "(S)Ljava/lang/Object;")?,
            contains: env.get_method_id(
                CIGAR,
                "containsOperator",
                "(Lhtsjdk/samtools/CigarOperator;)Z",
            )?,
            n: env.new_global_ref(n)?,
            string_class: env.new_global_ref(string_class)?,
        })
    }
}
pub(crate) struct ReadData<'a, 'j> {
    pub env: &'a mut JNIEnv<'j>,
    methods: &'a Methods,
    pub(crate) obj: JObject<'j>,
    flags: i32,
    read_group: Option<JObject<'j>>,
    mapped: Option<bool>,
    length: Option<usize>,
    start: Option<i32>,
    end: Option<i32>,
    reference: Option<JObject<'j>>,
    same_mate_reference_object: bool,
    mate_reference: Option<JObject<'j>>,
    cigar: Option<JObject<'j>>,
}
impl<'a, 'j> ReadData<'a, 'j> {
    pub(crate) fn getAttributeAsFloat(&mut self, name: Option<&str>) -> HtsResult<Option<f32>> {
        use crate::java_stack_trace::{self, AtJavaSite, Site};
        let site = |line| {
            Site::new(
                "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter",
                "getAttributeAsFloat",
                "SAMRecordToGATKReadAdapter.java",
                line,
            )
        };
        let env = &mut *self.env;
        crate::read_utils::assertAttributeNameIsLegal(env, name).at_pending(env, site(633))?;
        let key = env.new_string(name.unwrap_or_default())?;
        let attr = env
            .call_method(
                &self.obj,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&key).into()],
            )
            .at_pending(env, site(634))?
            .l()?;
        if attr.is_null() {
            return Ok(None);
        }
        if env.is_instance_of(&attr, "java/lang/Float")? {
            return Ok(Some(env.call_method(&attr, "floatValue", "()F", &[])?.f()?));
        }
        let s = env
            .call_method(&attr, "toString", "()Ljava/lang/String;", &[])
            .at_pending(env, site(644))?
            .l()?;
        match env
            .call_static_method(
                "java/lang/Float",
                "parseFloat",
                "(Ljava/lang/String;)F",
                &[(&s).into()],
            )
            .at_pending(env, site(644))
        {
            Ok(v) => Ok(Some(v.f()?)),
            Err(err) if env.exception_check()? => {
                let cause = env.exception_occurred()?;
                env.exception_clear()?;
                if !env.is_instance_of(&cause, "java/lang/NumberFormatException")? {
                    env.throw(cause)?;
                    return Err(err);
                }
                let message = env.new_string(format!(
                    "Attribute {} not of (or convertible to) type integer",
                    name.unwrap_or("null")
                ))?;
                Err(java_stack_trace::wrap_native_cause(
                    env,
                    &cause,
                    &message,
                    java_stack_trace::READ_ATTRIBUTE_TYPE_MISMATCH,
                    site(647),
                )?)
            }
            Err(e) => Err(e),
        }
    }
    pub(crate) fn hasAttribute(&mut self, name: Option<&str>) -> HtsResult<bool> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        let site = |line| {
            Site::new(
                "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter",
                "hasAttribute",
                "SAMRecordToGATKReadAdapter.java",
                line,
            )
        };
        crate::read_utils::assertAttributeNameIsLegal(self.env, name)
            .at_pending(self.env, site(606))?;
        let key = self.env.new_string(name.unwrap_or_default())?;
        Ok(!self
            .env
            .call_method(
                &self.obj,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&key).into()],
            )
            .at_pending(self.env, site(607))?
            .l()?
            .is_null())
    }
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
            read_group: None,
            length: None,
            start: None,
            end: None,
            reference: None,
            same_mate_reference_object: false,
            mate_reference: None,
            cigar: None,
        })
    }
    #[allow(non_snake_case)]
    /// mapped() retains the immutable input name in this record's JNI frame. A writer
    /// may change the SAMRecord header in apply, but it cannot change this captured String.
    pub(crate) fn retainedContig(
        &mut self,
    ) -> (&mut JNIEnv<'j>, Option<&jni::objects::JString<'j>>) {
        (&mut *self.env, self.reference.as_ref().map(Into::into))
    }
    pub(crate) fn getCigar(&mut self) -> HtsResult<JObject<'j>> {
        self.methods.cigar.call(self.env, &self.obj)
    }
    pub(crate) fn getCigarElements(&mut self) -> HtsResult<Vec<(String, i32)>> {
        let cigar = self.getCigar()?;
        let count = self
            .env
            .call_method(&cigar, "numCigarElements", "()I", &[])?
            .i()?;
        let mut elements = Vec::with_capacity(count as usize);
        for i in 0..count {
            let entry = self
                .env
                .call_method(
                    &cigar,
                    "getCigarElement",
                    "(I)Lhtsjdk/samtools/CigarElement;",
                    &[i.into()],
                )?
                .l()?;
            let op = self
                .env
                .call_method(
                    &entry,
                    "getOperator",
                    "()Lhtsjdk/samtools/CigarOperator;",
                    &[],
                )?
                .l()?;
            let name = crate::reference_types::text(self.env, &op, "name")?;
            let len = self.env.call_method(&entry, "getLength", "()I", &[])?.i()?;
            elements.push((name, len));
            self.env.delete_local_ref(op)?;
            self.env.delete_local_ref(entry)?;
        }
        Ok(elements)
    }
    pub(crate) fn getAttributeAsString(&mut self, tag: &str) -> HtsResult<Option<String>> {
        let object = self.attribute_as_java_string(tag)?;
        if object.is_null() {
            return Ok(None);
        }
        Ok(Some(
            self.env
                .get_string(&jni::objects::JString::from(object))?
                .into(),
        ))
    }

    pub(crate) fn attribute_as_java_string(&mut self, tag: &str) -> HtsResult<JObject<'j>> {
        let key = self.env.new_string(tag)?;
        let value = self
            .env
            .call_method(
                &self.obj,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&key).into()],
            )?
            .l()?;
        if value.is_null() {
            return Ok(value);
        }
        self.attribute_value_as_java_string(value)
    }
    fn attribute_value_as_java_string(&mut self, value: JObject) -> HtsResult<JObject<'j>> {
        if self.env.is_instance_of(&value, "[B")? {
            let charset = self
                .env
                .get_static_field(
                    "java/nio/charset/StandardCharsets",
                    "UTF_8",
                    "Ljava/nio/charset/Charset;",
                )?
                .l()?;
            return Ok(self.env.new_object(
                "java/lang/String",
                "([BLjava/nio/charset/Charset;)V",
                &[(&value).into(), (&charset).into()],
            )?);
        }
        Ok(self
            .env
            .call_method(value, "toString", "()Ljava/lang/String;", &[])?
            .l()?)
    }

    pub(crate) fn getReadGroup(&mut self) -> HtsResult<Option<String>> {
        if !self.hasReadGroup()? {
            return Ok(None);
        }
        self.getAttributeAsString("RG")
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
        if let Some(end) = self.end {
            return Ok(end);
        }
        let end = self.methods.end.call(self.env, &self.obj)?;
        self.end = Some(end);
        Ok(end)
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
            callBoolean(
                env, first, equals,
                &[jvalue { l: second.as_raw() }],
            )
        }?)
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
        if name.is_null() {
            return Ok(false);
        }
        // "*" is exactly one UTF-16 unit. Check the current name directly, even
        // when consecutive records use different contigs or SAMRecord is reused.
        let jni = self.env.get_native_interface();
        let mut unit = 0u16;
        // SAFETY: both getters return a live Java String. The one-unit region
        // is in bounds only after the length check, and unit is writable.
        unsafe {
            let length = (**jni)
                .GetStringLength
                .ok_or(jni::errors::Error::NullPtr("GetStringLength"))?;
            if length(jni, name.as_raw()) != 1 {
                return Ok(true);
            }
            let region = (**jni)
                .GetStringRegion
                .ok_or(jni::errors::Error::NullPtr("GetStringRegion"))?;
            region(jni, name.as_raw(), 0, 1, &mut unit);
            if self.env.exception_check()? {
                return Err(jni::errors::Error::JavaException.into());
            }
        }
        Ok(unit != u16::from(b'*'))
    }
    pub(crate) fn mapped(&mut self) -> HtsResult<bool> {
        self.mappedWithHeader(None).map(|(mapped, _)| mapped)
    }
    pub(crate) fn mappedWithHeader(
        &mut self,
        header: Option<&crate::read_walker::source::Header>,
    ) -> HtsResult<(bool, Option<i32>)> {
        if self.flags & 4 != 0 || self.mapped == Some(false) {
            return Ok((false, None));
        }
        if header.is_none() && self.mapped == Some(true) {
            return Ok((true, None));
        }
        if self.reference.is_none() {
            self.reference = Some(self.methods.reference.call(self.env, &self.obj)?);
        }
        let name = self.reference.as_ref().expect("retained reference name");
        let cached = match header {
            Some(h) if !name.is_null() => h.cachedMappedSequenceIndex(self.env, name)?,
            _ => None,
        };
        // A cache hit has the identical Java String previously accepted by mapped(). That
        // String cannot be the no-alignment sentinel. Its index belongs to this header.
        let mapped = self.mapped == Some(true)
            || ((cached.is_some() || self.hasReference(false)?) && self.getStart()? != 0);
        self.mapped = Some(mapped);
        Ok((mapped, cached))
    }
    pub(crate) fn mate_mapped(&mut self) -> HtsResult<bool> {
        if self.flags & 8 != 0 {
            return Ok(false);
        }
        if self.mapped == Some(true) {
            if self.mate_reference.is_none() {
                self.mate_reference = Some(self.methods.mate_reference.call(self.env, &self.obj)?);
            }
            // mapped() already accepted this immutable String as a real reference name.
            self.same_mate_reference_object = self.env.is_same_object(
                self.reference.as_ref().expect("mapped reference"),
                self.mate_reference.as_ref().expect("retrieved mate reference"),
            )?;
        }
        Ok((self.same_mate_reference_object || self.hasReference(true)?)
            && self.methods.mate_start.call(self.env, &self.obj)? != 0)
    }
    pub(crate) fn sameContig(&mut self) -> HtsResult<bool> {
        // FlagStat requests contigs only after mapped() and mate_mapped() have both succeeded.
        if self.same_mate_reference_object {
            return Ok(true);
        }
        let r = self.reference.as_ref().expect("mapped read contig");
        let m = self.mate_reference.as_ref().expect("mapped mate contig");
        // mate_mapped already checked object identity above.
        Self::namesEqual(self.env, self.methods.equals, r, m)
    }
    pub(crate) fn getReferenceIndexIn(
        &mut self,
        header: &crate::read_walker::source::Header,
    ) -> HtsResult<i32> {
        if !self.mapped()? {
            return Ok(-1);
        }
        if self.reference.is_none() {
            self.reference = Some(self.methods.reference.call(self.env, &self.obj)?);
        }
        header.getSequenceIndex(
            self.env,
            self.reference.as_ref().expect("retained mapped contig"),
        )
    }
    pub(crate) fn getReferenceIndex(&mut self) -> HtsResult<i32> {
        let x = self.methods.ref_index.call(self.env, &self.obj)?;
        if x.is_null() {
            return Ok(-1);
        }
        self.methods.int_value.call(self.env, &x)
    }
    pub(crate) fn getContig(&mut self) -> HtsResult<JObject<'j>> {
        if !self.mapped()? {
            return Ok(JObject::null());
        }
        self.methods.reference.call(self.env, &self.obj)
    }

    fn copyArray(&mut self, get: ObjMethod) -> HtsResult<Vec<u8>> {
        let raw = get.call(self.env, &self.obj)?;
        if raw.is_null() {
            return Ok(Vec::new());
        }
        Ok(self.env.convert_byte_array(JByteArray::from(raw))?)
    }

    pub(crate) fn getBasesNoCopy(&mut self) -> HtsResult<Vec<u8>> {
        self.copyArray(self.methods.bases)
    }

    pub(crate) fn getBaseQualitiesNoCopy(&mut self) -> HtsResult<Vec<u8>> {
        self.copyArray(self.methods.quals)
    }

    fn attributeValue(&mut self, name: &str) -> HtsResult<JObject<'j>> {
        // The optical-duplicate filter always passes the same immutable String.
        // Cache its JNI binding for this traversal only. Attribute values still
        // come from each record via the original virtual getAttribute(String).
        if name == "OD" {
            let binding = &self.methods.optical_tag;
            if binding.get().is_none() {
                let key = self.env.auto_local(self.env.new_string(name)?);
                let key = self.env.new_global_ref(&key)?;
                let id = self.env.get_method_id(
                    SAM, "getAttribute", "(Ljava/lang/String;)Ljava/lang/Object;",
                )?;
                let _ = binding.set((id, key));
            }
            let (id, key) = binding.get().expect("initialized optical tag");
            // SAFETY: SamReader yields SAMRecords, and the retained String
            // and object result match the method descriptor resolved above.
            return Ok(unsafe {
                callObject(self.env, &self.obj, *id, &[jvalue { l: key.as_obj().as_raw() }])?
            });
        }
        let key = self.env.new_string(name)?;
        Ok(self
            .env
            .call_method(
                &self.obj,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&key).into()],
            )?
            .l()?)
    }

    pub(crate) fn getAttributeAsInteger(&mut self, name: &str) -> HtsResult<Option<i32>> {
        let value = self.attributeValue(name)?;
        if value.is_null() {
            return Ok(None);
        }
        if self.env.is_instance_of(&value, "java/lang/Integer")? {
            return Ok(Some(
                self.env.call_method(value, "intValue", "()I", &[])?.i()?,
            ));
        }
        let text = self
            .env
            .call_method(value, "toString", "()Ljava/lang/String;", &[])?
            .l()?;
        match self.env.call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[(&text).into()],
        ) {
            Ok(v) => Ok(Some(v.i()?)),
            Err(e) if self.env.exception_check()? => {
                let thrown = self.env.exception_occurred()?;
                self.env.exception_clear()?;
                if self
                    .env
                    .is_instance_of(&thrown, "java/lang/NumberFormatException")?
                {
                    return Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: Attribute {name} not of (or convertible to) type integer")));
                }
                self.env.throw(thrown)?;
                Err(e.into())
            }
            Err(e) => Err(e.into()),
        }
    }

    pub(crate) fn getAttributeAsByteArray(&mut self, name: &str) -> HtsResult<Option<Vec<u8>>> {
        let raw = self.attributeValue(name)?;
        if raw.is_null() {
            return Ok(None);
        }
        let bytes = if self.env.is_instance_of(&raw, "[B")? {
            raw
        } else if self.env.is_instance_of(&raw, "java/lang/String")? {
            let charset = self
                .env
                .get_static_field(
                    "java/nio/charset/StandardCharsets",
                    "UTF_8",
                    "Ljava/nio/charset/Charset;",
                )?
                .l()?;
            self.env
                .call_method(
                    raw,
                    "getBytes",
                    "(Ljava/nio/charset/Charset;)[B",
                    &[(&charset).into()],
                )?
                .l()?
        } else {
            return Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: Attribute {name} not of (or convertible to) type byte array")));
        };
        Ok(Some(self.env.convert_byte_array(JByteArray::from(bytes))?))
    }

    pub(crate) fn endIsHardClipped(&mut self, first: bool) -> HtsResult<bool> {
        // The adapter's getCigar returns an empty Cigar for a null SAM CIGAR.
        // The filter only inspects its immutable edge operator.
        let cigar = self.methods.cigar.call(self.env, &self.obj)?;
        let method = if first {
            "getFirstCigarElement"
        } else {
            "getLastCigarElement"
        };
        let edge = if cigar.is_null() {
            JObject::null()
        } else {
            self.env
                .call_method(cigar, method, "()Lhtsjdk/samtools/CigarElement;", &[])?
                .l()?
        };
        if edge.is_null() {
            self.env.throw_new("java/lang/NullPointerException",format!(
                r#"Cannot invoke "htsjdk.samtools.CigarElement.getOperator()" because the return value of "htsjdk.samtools.Cigar.{method}()" is null"#
            ))?;
            return Err(jni::errors::Error::JavaException.into());
        }
        let op = self
            .env
            .call_method(
                edge,
                "getOperator",
                "()Lhtsjdk/samtools/CigarOperator;",
                &[],
            )?
            .l()?;
        let hard_clip = self
            .env
            .get_static_field(
                "htsjdk/samtools/CigarOperator",
                "HARD_CLIP",
                "Lhtsjdk/samtools/CigarOperator;",
            )?
            .l()?;
        Ok(self.env.is_same_object(op, hard_clip)?)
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
        Ok(!self.read_group_value()?.is_null())
    }
    pub(crate) fn retain_read_group(&mut self) -> HtsResult<GlobalRef> {
        Ok(self.env.new_global_ref(self.read_group.as_ref().expect("retained RG"))?)
    }
    pub(crate) fn same_read_group(&mut self, previous: &JObject) -> HtsResult<bool> {
        self.read_group_value()?;
        let current = self.read_group.as_ref().expect("retained RG");
        Self::namesEqual(self.env, self.methods.equals, previous, current)
    }
    pub(crate) fn getSAMReadGroupRecord(&mut self, header: &JObject) -> HtsResult<JObject<'j>> {
        self.read_group_value()?;
        let value = self.read_group.as_ref().expect("retained RG");
        if value.is_null() { return Ok(JObject::null()); }
        Ok(self.env.call_method(header, "getReadGroup",
            "(Ljava/lang/String;)Lhtsjdk/samtools/SAMReadGroupRecord;", &[value.into()])?.l()?)
    }
    pub(crate) fn read_group_value(&mut self) -> HtsResult<&JObject<'j>> {
        if let Some(ref value) = self.read_group {
            return Ok(value);
        }
        // SAMTag.makeBinaryTag("RG") packs the first character in the low byte.
        const RG: i16 = i16::from_le_bytes(*b"RG");
        // SAFETY: rg is SAMRecord.getAttribute(short), resolved as returning Object.
        let g = unsafe {
            callObject(
                self.env, &self.obj, self.methods.rg,
                &[jvalue { s: RG }],
            )
        }?;
        if !g.is_null() {
            let class: &jni::objects::JClass = self.methods.string_class.as_obj().into();
            if !self.env.is_instance_of(&g, class)? {
                return Err(Failure(3, "non-string RG tag".into()));
            }
        }
        Ok(self.read_group.insert(g))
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
            callBoolean(
                self.env, cigar, self.methods.contains,
                &[jvalue {
                    l: self.methods.n.as_obj().as_raw(),
                }],
            )
        }?)
    }
}
