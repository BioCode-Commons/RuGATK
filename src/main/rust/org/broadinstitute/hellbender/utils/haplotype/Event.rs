//! Biallelic events, with allele creation and comparison delegated to HTSJDK.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};
const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
pub(crate) fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
pub(crate) fn bases(env: &mut JNIEnv, allele: &JObject) -> HtsResult<Vec<u8>> {
    let x = invoke!(env, allele, "getBases", "()[B", &[])?.l()?;
    let x = env.auto_local(JByteArray::from(x));
    Ok(env.convert_byte_array(&*x)?)
}
fn create<'j>(env: &mut JNIEnv<'j>, seq: &[u8], is_ref: bool) -> HtsResult<JObject<'j>> {
    let data = env.byte_array_from_slice(seq)?;
    Ok(env
        .call_static_method(
            ALLELE,
            "create",
            "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
            &[(&data).into(), is_ref.into()],
        )?
        .l()?)
}
pub(crate) fn same(env: &mut JNIEnv, a: &JObject, b: &JObject) -> HtsResult<bool> {
    Ok(invoke!(env, a, "equals", "(Ljava/lang/Object;)Z", &[b.into()])?.z()?)
}
pub struct Event {
    contig: String,
    start: i32,
    stop: i32,
    reference: GlobalRef,
    alternate: GlobalRef,
    ref_len: i32,
    alt_len: i32,
    attributes: Option<GlobalRef>,
}
impl Event {
    pub fn new(
        env: &mut JNIEnv,
        contig: &str,
        start: i32,
        reference: &JObject,
        alternate: &JObject,
    ) -> HtsResult<Self> {
        if !invoke!(env, reference, "isReference", "()Z", &[])?.z()? {
            return Err(invalid("ref is not ref"));
        }
        env.with_local_frame(12, |env| {
            let (r, a) = Self::makeMinimalRepresentation(env, reference, alternate)?;
            let ref_len = invoke!(env, &r, "length", "()I", &[])?.i()?;
            let alt_len = invoke!(env, &a, "length", "()I", &[])?.i()?;
            Ok(Self {
                contig: contig.to_owned(),
                start,
                stop: start.wrapping_add(ref_len).wrapping_sub(1),
                reference: r,
                alternate: a,
                ref_len,
                alt_len,
                attributes: None,
            })
        })
    }
    pub(crate) fn fromBases(
        env: &mut JNIEnv,
        contig: &str,
        start: i32,
        r: &[u8],
        a: &[u8],
    ) -> HtsResult<Self> {
        env.with_local_frame(8, |env| {
            let reference = create(env, r, true)?;
            let alternate = create(env, a, false)?;
            Self::new(env, contig, start, &reference, &alternate)
        })
    }
    fn makeMinimalRepresentation(
        env: &mut JNIEnv,
        reference: &JObject,
        alternate: &JObject,
    ) -> HtsResult<(GlobalRef, GlobalRef)> {
        if invoke!(env, reference, "length", "()I", &[])?.i()? != 1
            && invoke!(env, alternate, "length", "()I", &[])?.i()? != 1
        {
            let r = bases(env, reference)?;
            let a = bases(env, alternate)?;
            if !Self::differentLastBase(&r, &a) {
                if invoke!(
                    env,
                    reference,
                    "basesMatch",
                    "(Lhtsjdk/variant/variantcontext/Allele;)Z",
                    &[alternate.into()]
                )?
                .z()?
                {
                    return Err(invalid("ref and alt alleles are identical"));
                }
                let overlap = r
                    .iter()
                    .rev()
                    .zip(a.iter().rev())
                    .take_while(|(x, y)| x == y)
                    .count();
                let nr = create(env, &r[..r.len() - overlap], true)?;
                let na = create(env, &a[..a.len() - overlap], false)?;
                return Ok((env.new_global_ref(nr)?, env.new_global_ref(na)?));
            }
        }
        Ok((
            env.new_global_ref(reference)?,
            env.new_global_ref(alternate)?,
        ))
    }
    fn differentLastBase(r: &[u8], a: &[u8]) -> bool {
        r.is_empty() || a.is_empty() || r.last() != a.last()
    }
    pub fn ofWithoutAttributes(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Self> {
        env.with_local_frame(8, |env| {
            if !invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()? {
                return Err(invalid("variant must be biallelic"));
            }
            let contig = text(env, vc, "getContig")?;
            let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
            let r = invoke!(
                env,
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[]
            )?
            .l()?;
            let a = invoke!(
                env,
                vc,
                "getAlternateAllele",
                "(I)Lhtsjdk/variant/variantcontext/Allele;",
                &[0.into()]
            )?
            .l()?;
            Self::new(env, &contig, start, &r, &a)
        })
    }
    pub fn convertToVariantContext<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        source: &str,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(16, |env| {
            let src = env.new_string(source)?;
            let chr = env.new_string(&self.contig)?;
            let alleles = env.new_object_array(2, ALLELE, JObject::null())?;
            env.set_object_array_element(&alleles, 0, self.refAllele())?;
            env.set_object_array_element(&alleles, 1, self.altAllele())?;
            let list = env
                .call_static_method(
                    "java/util/Arrays",
                    "asList",
                    "([Ljava/lang/Object;)Ljava/util/List;",
                    &[(&alleles).into()],
                )?
                .l()?;
            let b = env.new_object(
                "htsjdk/variant/variantcontext/VariantContextBuilder",
                "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
                &[
                    (&src).into(),
                    (&chr).into(),
                    i64::from(self.start).into(),
                    i64::from(self.stop).into(),
                    (&list).into(),
                ],
            )?;
            let vc = invoke!(
                env,
                &b,
                "make",
                "()Lhtsjdk/variant/variantcontext/VariantContext;",
                &[]
            )?
            .l()?;
            if let Some(map) = &self.attributes {
                let info = invoke!(
                    env,
                    &vc,
                    "getCommonInfo",
                    "()Lhtsjdk/variant/variantcontext/CommonInfo;",
                    &[]
                )?
                .l()?;
                let entries = invoke!(env, map, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
                let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
                while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                    env.with_local_frame(4, |env| -> HtsResult<()> {
                        let pair = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                        let key =
                            invoke!(env, &pair, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
                        let val =
                            invoke!(env, &pair, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
                        invoke!(
                            env,
                            &info,
                            "putAttribute",
                            "(Ljava/lang/String;Ljava/lang/Object;)V",
                            &[(&key).into(), (&val).into()]
                        )?;
                        Ok(())
                    })?;
                }
            }
            Ok(vc)
        })
    }
    pub fn getContig(&self) -> &str {
        &self.contig
    }
    pub fn getStart(&self) -> i32 {
        self.start
    }
    pub fn getEnd(&self) -> i32 {
        self.stop
    }
    pub(crate) fn referenceLength(&self) -> i32 {
        self.ref_len
    }
    pub fn refAllele(&self) -> &JObject<'static> {
        self.reference.as_obj()
    }
    pub fn altAllele(&self) -> &JObject<'static> {
        self.alternate.as_obj()
    }
    pub fn isSNP(&self) -> bool {
        self.ref_len == 1 && self.alt_len == 1
    }
    pub fn isIndel(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.ref_len != self.alt_len
            && !invoke!(env, &self.alternate, "isSymbolic", "()Z", &[])?.z()?)
    }
    pub fn isSimpleInsertion(&self) -> bool {
        self.ref_len == 1 && self.alt_len > 1
    }
    pub fn isSimpleDeletion(&self) -> bool {
        self.ref_len > 1 && self.alt_len == 1
    }
    pub fn isMNP(&self) -> bool {
        self.ref_len > 1 && self.ref_len == self.alt_len
    }
    pub fn setVariantAttribute(
        &mut self,
        env: &mut JNIEnv,
        key: &str,
        value: &str,
    ) -> HtsResult<()> {
        env.with_local_frame(6, |env| {
            let map = match &self.attributes {
                Some(m) => m,
                None => {
                    let m = env.new_object("java/util/HashMap", "()V", &[])?;
                    self.attributes.insert(env.new_global_ref(m)?)
                }
            };
            let k = env.new_string(key)?;
            let v = env.new_string(value)?;
            invoke!(
                env,
                map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&k).into(), (&v).into()]
            )?;
            Ok(())
        })
    }
    // GATK excludes contig and attributes from event equality.
    pub fn equals(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<bool> {
        Ok(self.start == other.start
            && same(env, self.refAllele(), other.refAllele())?
            && same(env, self.altAllele(), other.altAllele())?)
    }
    pub fn hashCode(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        env.with_local_frame(8, |env| {
            let b = env.new_object(
                "org/apache/commons/lang3/builder/HashCodeBuilder",
                "()V",
                &[],
            )?;
            invoke!(
                env,
                &b,
                "append",
                "(I)Lorg/apache/commons/lang3/builder/HashCodeBuilder;",
                &[self.start.into()]
            )?;
            for allele in [self.refAllele(), self.altAllele()] {
                invoke!(
                    env,
                    &b,
                    "append",
                    "(Ljava/lang/Object;)Lorg/apache/commons/lang3/builder/HashCodeBuilder;",
                    &[allele.into()]
                )?;
            }
            Ok(invoke!(env, &b, "hashCode", "()I", &[])?.i()?)
        })
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        env.with_local_frame(8, |env| {
            let pos = if self.start == self.stop {
                self.start.to_string()
            } else {
                format!("{}-{}", self.start, self.stop)
            };
            let r = text(env, self.refAllele(), "toString")?;
            let a = text(env, self.altAllele(), "toString")?;
            let attrs = match &self.attributes {
                Some(m) => text(env, m.as_obj(), "toString")?,
                None => "null".to_owned(),
            };
            Ok(format!(
                "[Event @ {}:{pos}, {r}->{a}, {attrs}]",
                self.contig
            ))
        })
    }
}
