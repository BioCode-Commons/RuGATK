//! Database IDs and overlap flags for variants starting at the queried position.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{AutoLocal, JByteArray, JObject},
    JNIEnv,
};

const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
const BUILDER: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
const VC_CTOR: &str = "(Lhtsjdk/variant/variantcontext/VariantContext;)V";

fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

/// Event.equals compares start and the two HTSJDK alleles. The caller
/// validates contigs before comparing events.
struct Event<'j> {
    start: i32,
    reference: AutoLocal<'j, JObject<'j>>,
    alternate: AutoLocal<'j, JObject<'j>>,
}
impl<'j> Event<'j> {
    fn ofWithoutAttributes(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<Self> {
        if !invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()? {
            return Err(invalid("variant must be biallelic"));
        }
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let alternate = invoke!(
            env,
            vc,
            "getAlternateAllele",
            "(I)Lhtsjdk/variant/variantcontext/Allele;",
            &[0.into()]
        )?
        .l()?;
        let mut event = Self {
            start,
            reference: env.auto_local(reference),
            alternate: env.auto_local(alternate),
        };
        if !invoke!(env, &event.reference, "isReference", "()Z", &[])?.z()? {
            return Err(invalid("ref is not ref"));
        }
        event.makeMinimalRepresentation(env)?;
        Ok(event)
    }

    fn makeMinimalRepresentation(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<()> {
        if invoke!(env, &self.reference, "length", "()I", &[])?.i()? == 1
            || invoke!(env, &self.alternate, "length", "()I", &[])?.i()? == 1
        {
            return Ok(());
        }
        let bases = |env: &mut JNIEnv, a: &JObject| -> HtsResult<Vec<u8>> {
            let raw = invoke!(env, a, "getBases", "()[B", &[])?.l()?;
            let raw = env.auto_local(JByteArray::from(raw));
            Ok(env.convert_byte_array(&*raw)?)
        };
        let r = bases(env, &self.reference)?;
        let a = bases(env, &self.alternate)?;
        let n = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        if n == 0 {
            return Ok(());
        }
        if invoke!(
            env,
            &self.reference,
            "basesMatch",
            "(Lhtsjdk/variant/variantcontext/Allele;)Z",
            &[(&*self.alternate).into()]
        )?
        .z()?
        {
            return Err(invalid("ref and alt alleles are identical"));
        }
        let trim = |env: &mut JNIEnv<'j>, bases: &[u8], is_ref: bool| -> HtsResult<_> {
            let bytes = env.byte_array_from_slice(&bases[..bases.len() - n])?;
            let bytes = env.auto_local(bytes);
            let allele = env
                .call_static_method(
                    ALLELE,
                    "create",
                    "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
                    &[(&*bytes).into(), is_ref.into()],
                )?
                .l()?;
            Ok(env.auto_local(allele))
        };
        self.reference = trim(env, &r, true)?;
        self.alternate = trim(env, &a, false)?;
        Ok(())
    }

    fn equals(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<bool> {
        Ok(self.start == other.start
            && invoke!(
                env,
                &self.reference,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&*other.reference).into()]
            )?
            .z()?
            && invoke!(
                env,
                &self.alternate,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&*other.alternate).into()]
            )?
            .z()?)
    }
}

/// Finish the entire biallelic split before converting any item to an event.
/// In particular, lazy GT decoding, likelihood selection and SAC parsing can
/// fail even when the selected assignment will clear genotype annotations.
fn splitVariantContextToEvents<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
) -> HtsResult<Vec<Event<'j>>> {
    use crate::allele_subsetting_utils::subset::{subsetAlleles, GenotypeAssignmentMethod};
    use crate::gatk_variant_context_utils as utils;
    if !invoke!(env, vc, "isVariant", "()Z", &[])?.z()? {
        return Ok(Vec::new());
    }
    if invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()? {
        return Ok(vec![Event::ofWithoutAttributes(env, vc)?]);
    }
    let gs = invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()?;
    let gs = env.auto_local(gs);
    // Both branches select SET_TO_NO_CALL_NO_ANNOTATIONS for this caller.
    utils::hasHetNonRef(env, &gs)?;
    let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
    let alts = env.auto_local(alts);
    let size = invoke!(env, &alts, "size", "()I", &[])?.i()?;
    env.ensure_local_capacity(size.saturating_mul(3).saturating_add(16))?;
    let mut biallelics = Vec::with_capacity(size as usize);
    for i in 0..size {
        let pair = env.with_local_frame_returning_local(48, |env| -> HtsResult<_> {
            let alt = invoke!(env, &alts, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let b = env.new_object(BUILDER, VC_CTOR, &[vc.into()])?;
            let pair = utils::biallelic_alleles(env, vc, &alt)?;
            invoke!(
                env,
                &b,
                "alleles",
                "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&pair).into()]
            )?;
            let attrs = invoke!(env, vc, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
            let keys = invoke!(env, &attrs, "keySet", "()Ljava/util/Set;", &[])?.l()?;
            let it = invoke!(env, &keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let key = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let key = env.auto_local(key);
                let updated = invoke!(
                    env,
                    &b,
                    "rmAttribute",
                    "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                    &[(&*key).into()]
                )?
                .l()?;
                env.delete_local_ref(updated)?;
            }
            let original = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let subset = subsetAlleles(
                env,
                &original,
                2,
                &alleles,
                &pair,
                GenotypeAssignmentMethod::SetToNoCallNoAnnotations,
            )?;
            invoke!(env,&b,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&subset).into()])?;
            let item = invoke!(
                env,
                &b,
                "make",
                "()Lhtsjdk/variant/variantcontext/VariantContext;",
                &[]
            )?
            .l()?;
            Ok(utils::trimAlleles(env, &item, true, true)?)
        })?;
        biallelics.push(env.auto_local(pair));
    }
    biallelics
        .iter()
        .map(|item| Event::ofWithoutAttributes(env, item))
        .collect()
}

fn getRsID(env: &mut JNIEnv, sources: &JObject, vc: &JObject) -> HtsResult<Option<String>> {
    if sources.is_null() {
        return Err(invalid("rsIDSourceVCs cannot be null"));
    }
    if vc.is_null() {
        return Err(invalid("vcToAnnotate cannot be null"));
    }
    let targets = splitVariantContextToEvents(env, vc)?;
    let it = invoke!(env, sources, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let it = env.auto_local(it);
    let mut ids = Vec::new();
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let source = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if invoke!(env, &source, "isFiltered", "()Z", &[])?.z()? {
                return Ok(());
            }
            if text(env, &source, "getContig")? != text(env, vc, "getContig")? {
                return Err(invalid(&format!(
                    "source rsID VariantContext {} is not on same chromosome as vcToAnnotate {}",
                    text(env, &source, "toString")?,
                    text(env, vc, "toString")?
                )));
            }
            for candidate in splitVariantContextToEvents(env, &source)? {
                for target in &targets {
                    if candidate.equals(env, target)? {
                        ids.push(text(env, &source, "getID")?);
                        return Ok(());
                    }
                }
            }
            Ok(())
        })?;
    }
    Ok((!ids.is_empty()).then(|| ids.join(";")))
}

pub fn annotateRsIDFromValues<'j>(
    env: &mut JNIEnv<'j>,
    sources: &JObject,
    vc: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(24, |env| {
        let Some(mut id) = getRsID(env, sources, vc)? else {
            return Ok(env.new_local_ref(vc)?);
        };
        let b = env.new_object(BUILDER, VC_CTOR, &[vc.into()])?;
        if invoke!(env, vc, "hasID", "()Z", &[])?.z()? {
            let previous = text(env, vc, "getID")?;
            // GATK tests the complete joined substring rather than ID tokens.
            if previous.contains(&id) {
                return Ok(env.new_local_ref(vc)?);
            }
            id = format!("{previous};{id}");
        }
        let id = env.new_string(id)?;
        invoke!(
            env,
            &b,
            "id",
            "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&id).into()]
        )?;
        Ok(invoke!(
            env,
            &b,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?)
    })
}

pub struct VariantOverlapAnnotator<F> {
    pub dbSNP: Option<F>,
    pub overlaps: Vec<(F, String)>,
}

impl<F> VariantOverlapAnnotator<F> {
    pub fn getOverlapNames(&self) -> impl Iterator<Item = &str> {
        self.overlaps.iter().map(|(_, n)| n.as_str())
    }

    pub fn annotateRsID<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        getValues: impl FnOnce(&mut JNIEnv<'j>, &F, i32) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        let Some(db) = &self.dbSNP else {
            return Ok(env.new_local_ref(vc)?);
        };
        let start = interval(env, vc)?.getStart();
        let sources = getValues(env, db, start)?;
        let sources = env.auto_local(sources);
        annotateRsIDFromValues(env, &sources, vc)
    }

    pub fn annotateOverlaps<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        mut getValues: impl FnMut(&mut JNIEnv<'j>, &F, i32) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        if self.overlaps.is_empty() {
            return Ok(env.new_local_ref(vc)?);
        }
        let start = interval(env, vc)?.getStart();
        let mut annotated = env.auto_local(env.new_local_ref(vc)?);
        for (feature, name) in &self.overlaps {
            let sources = getValues(env, feature, start)?;
            let sources = env.auto_local(sources);
            let updated = self.annotateOverlap(env, &sources, name, &annotated)?;
            annotated = env.auto_local(updated);
        }
        Ok(annotated.forget())
    }

    pub fn annotateOverlap<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sources: &JObject,
        key: &str,
        vc: &JObject,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(24,|env|{
            if self.overlaps.is_empty() || getRsID(env,sources,vc)?.is_none(){return Ok(env.new_local_ref(vc)?);}
            let b=env.new_object(BUILDER,VC_CTOR,&[vc.into()])?;
            let key=env.new_string(key)?;
            let value=env.get_static_field("java/lang/Boolean","TRUE","Ljava/lang/Boolean;")?.l()?;
            invoke!(env,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&key).into(),(&value).into()])?;
            Ok(invoke!(env,&b,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?)
        })
    }
}

fn interval(env: &mut JNIEnv, vc: &JObject) -> HtsResult<SimpleInterval> {
    env.with_local_frame(8, |env| {
        let name = text(env, vc, "getContig")?;
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, vc, "getEnd", "()I", &[])?.i()?;
        SimpleInterval::new(Some(&name), start, end).map_err(|e| invalid(&e.to_string()))
    })
}
