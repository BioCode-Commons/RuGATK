//! Genotype merging, depth and allele reindexing from GATK 4.7.0.0's reference-confidence merger.
#![allow(non_snake_case)]
use crate::genotype_index_calculator::newToOldGenotypeMap;

#[cfg(feature = "native-genotypes")]
pub mod native_annotations {
    use crate::{
        allele_subsetting_utils::native::{remapALengthList, remapRLengthList},
        failure::HtsResult,
    };
    use ruhtsjdk::htsjdk::variant::{variantcontext::VariantAttribute as Value, vcf::VCFHeaderLineCount};

    pub fn generateAnnotationValueVector(
        count: VCFHeaderLineCount, original: Vec<Value>, indices: &[i32],
    ) -> HtsResult<Vec<Value>> {
        match count {
            VCFHeaderLineCount::A => remapALengthList(original, indices, Value::Null),
            VCFHeaderLineCount::R => remapRLengthList(original, indices, Value::Null),
            _ => Ok(original),
        }
    }
}

/// generatePL(Genotype, int[]), receiving the original HTSJDK Genotype.getPL() result.
pub fn generatePL(
    old_pls: Option<&[i32]>,
    genotype_index_map_by_ploidy: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map=genotype_index_map_by_ploidy.ok_or("java.lang.NullPointerException: Cannot read the array length because \"genotypeIndexMapByPloidy\" is null")?;
    map.iter().map(|&i|{
        let values=old_pls.ok_or("java.lang.NullPointerException: Cannot load from int array because \"oldPLs\" is null")?;
        values.get(i as usize).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",values.len()))
    }).collect()
}

/// The PL branch of mergeRefConfidenceGenotypes, after its per-sample allele mapping.
pub fn remap_sample_pl(
    ploidy: i32,
    per_sample_indexes_of_relevant_alleles: Option<&[i32]>,
    old_pls: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map = newToOldGenotypeMap(ploidy, per_sample_indexes_of_relevant_alleles)?;
    generatePL(old_pls, Some(&map))
}

/// Select alternate-only (A) or reference-inclusive (R) FORMAT vectors.
/// Other header counts retain the original Java list, including its identity.
#[cfg(feature = "htsjdk-jni")]
pub fn generateAnnotationValueVector<'j>(
    env: &mut jni::JNIEnv<'j>,
    count: &jni::objects::JObject,
    original: &jni::objects::JObject,
    indices: &[i32],
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    use crate::allele_subsetting_utils::{remapALengthList, remapRLengthList};
    use jni::objects::JObject;
    let name = jni::objects::JString::from(
        env.call_method(count, "name", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    let kind: String = env.get_string(&name)?.into();
    match kind.as_str() {
        "A" => remapALengthList(env, original, indices, &JObject::null()),
        "R" => remapRLengthList(env, original, indices, &JObject::null()),
        _ => env.new_local_ref(original),
    }
}

#[cfg(feature = "htsjdk-jni")]
pub use germline::{
    calculateVCDepth, collectTargetAlleles, determineReferenceAlleleGivenReferenceBase,
    getBestDepthValue, nonSymbolicAlleles, remapAlleles, replaceWithNoCallsAndDels, GermlineMerger,
    MergeOptions, ReferenceConfidenceVariantContextMerger, VCWithNewAlleles,
};
#[cfg(feature = "htsjdk-jni")]
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum MergeInput {
    External,
    DatabaseAllSites,
    DatabaseVariants,
    /// Private by-variant traversal supplies the VC itself, at its own start.
    DatabaseRecord,
}

#[cfg(feature = "htsjdk-jni")]
mod germline {
    use super::MergeInput;
    use crate::{
        allele_subsetting_utils::{generateAD, int_values, AlleleConstants, MappingError},
        gatk_variant_context_utils::germline::{makeGenotypeCall, AlleleList},
        genotype_gvcfs_engine::{builder, exclude_bound, make, set_alleles, GenotypeView},
        genotype_index_calculator::in_process::newToOldGenotypeMap,
        genotype_utils::should_call_bound,
        instance_method::invoke,
    };
    use jni::{
        errors::Result as JniResult,
        objects::{JIntArray, JObject},
        JNIEnv,
    };

    // Java callers can supply an arbitrary Locatable, including one with
    // observable virtual accessors. A Rust traversal already owns an immutable
    // interval and the unboxed base. Do not rebuild a Java interval for it.
    #[derive(Clone, Copy)]
    enum MergeLocus<'a, 'l, 'b> {
        Locatable(&'a JObject<'l>, &'a JObject<'b>),
        Interval(&'a crate::simple_interval::SimpleInterval, i8),
    }
    impl MergeLocus<'_, '_, '_> {
        fn getStart(self, env: &mut JNIEnv) -> JniResult<i32> {
            match self {
                Self::Locatable(loc, _) => invoke!(env, loc, "getStart", "()I", &[])?.i(),
                Self::Interval(loc, _) => Ok(loc.getStart()),
            }
        }
        fn getContig<'j>(self, env: &mut JNIEnv<'j>) -> JniResult<JObject<'j>> {
            match self {
                Self::Locatable(loc, _) => {
                    invoke!(env, loc, "getContig", "()Ljava/lang/String;", &[])?.l()
                }
                Self::Interval(loc, _) => Ok(env.new_string(loc.getContig())?.into()),
            }
        }
        fn reference<'j>(self, env: &mut JNIEnv<'j>, vcs: &JObject) -> JniResult<JObject<'j>> {
            let (loc, base) = match self {
                Self::Locatable(loc, base) => {
                    return determineReferenceAlleleGivenReferenceBase(env, vcs, loc, base)
                }
                Self::Interval(loc, base) => (loc, base),
            };
            let selected = crate::gatk_variant_context_utils::germline::determineReferenceAllele(
                env,
                vcs,
                |env, vc| Ok(loc.getStart() == invoke!(env, vc, "getStart", "()I", &[])?.i()?),
            )?;
            if !selected.is_null() {
                return Ok(selected);
            }
            createReferenceAllele(env, base)
        }
    }

    /// A boxed reference base is only used if every event is spanning.
    pub fn determineReferenceAlleleGivenReferenceBase<'j>(
        env: &mut JNIEnv<'j>,
        vcs: &JObject,
        loc: &JObject,
        refBase: &JObject,
    ) -> JniResult<JObject<'j>> {
        let selected = crate::gatk_variant_context_utils::germline::determineReferenceAllele(
            env,
            vcs,
            |env, vc| crate::gatk_variant_context_utils::germline::contextMatchesLoc(env, vc, loc),
        )?;
        if !selected.is_null() || refBase.is_null() {
            return Ok(selected);
        }
        let base = invoke!(env, refBase, "byteValue", "()B", &[])?.b()?;
        createReferenceAllele(env, base)
    }
    fn createReferenceAllele<'j>(env: &mut JNIEnv<'j>, base: i8) -> JniResult<JObject<'j>> {
        env.call_static_method(
            ALLELE,
            "create",
            "(BZ)Lhtsjdk/variant/variantcontext/Allele;",
            &[base.into(), true.into()],
        )?
        .l()
    }

    const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
    fn add(env: &mut JNIEnv, list: &JObject, value: &JObject) -> JniResult<()> {
        invoke!(env, list, "add", "(Ljava/lang/Object;)Z", &[value.into()])?;
        Ok(())
    }
    // HTSJDK alternate sublists and the merged ArrayList have different
    // receiver and iterator classes. Keep their method bindings separate.
    // Calls still check the live receiver class, including its class loader.
    use crate::instance_method::InstanceMethod;
    struct AlleleTraversal {
        iterator: InstanceMethod,
        has_next: InstanceMethod,
        next: InstanceMethod,
    }
    static ALTERNATES: AlleleTraversal = AlleleTraversal::new();
    static MERGED: AlleleTraversal = AlleleTraversal::new();
    impl AlleleTraversal {
        const fn new() -> Self {
            Self {
                iterator: InstanceMethod::new("iterator", "()Ljava/util/Iterator;"),
                has_next: InstanceMethod::new("hasNext", "()Z"),
                next: InstanceMethod::new("next", "()Ljava/lang/Object;"),
            }
        }
        fn for_each<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            list: &JObject,
            mut visit: impl FnMut(&mut JNIEnv<'j>, &JObject<'j>) -> JniResult<()>,
        ) -> JniResult<()> {
            let it = self.iterator.call(env, list, &[])?.l()?;
            let it = env.auto_local(it);
            while self.has_next.call(env, &*it, &[])?.z()? {
                let item = self.next.call(env, &*it, &[])?.l()?;
                let item = env.auto_local(item);
                visit(env, &item)?;
            }
            Ok(())
        }
    }
    fn start_list<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        first: &JObject,
    ) -> JniResult<JObject<'j>> {
        let count = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?;
        let out = env.new_object("java/util/ArrayList", "(I)V", &[count.into()])?;
        add(env, &out, first)?;
        Ok(out)
    }

    /// Keep the original NON_REF object. Spanning deletions are represented
    /// by the canonical HTSJDK SPAN_DEL only in the germline branch.
    pub fn replaceWithNoCallsAndDels<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        doSomaticMerge: bool,
    ) -> JniResult<JObject<'j>> {
        if vc.is_null() {
            env.throw_new(
                "java/lang/IllegalArgumentException",
                "Null object is not allowed here.",
            )?;
            return Err(jni::errors::Error::JavaException);
        }
        let no_call = env
            .get_static_field(ALLELE, "NO_CALL", "Lhtsjdk/variant/variantcontext/Allele;")?
            .l()?;
        let no_call = env.auto_local(no_call);
        let result = start_list(env, vc, &no_call)?;
        let alt = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        let alt = env.auto_local(alt);
        let constants = AlleleConstants::new(env)?;
        ALTERNATES.for_each(env, &alt, |env, a| {
            if invoke!(
                env,
                a,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[constants.non_ref().into()]
            )?
            .z()?
            {
                return add(env, &result, a);
            }
            if !doSomaticMerge {
                let len = invoke!(env, a, "length", "()I", &[])?.i()?;
                let reference = invoke!(
                    env,
                    vc,
                    "getReference",
                    "()Lhtsjdk/variant/variantcontext/Allele;",
                    &[]
                )?
                .l()?;
                let reference = env.auto_local(reference);
                if len < invoke!(env, &*reference, "length", "()I", &[])?.i()? {
                    return add(env, &result, constants.span_del());
                }
            }
            add(env, &result, &no_call)
        })?;
        Ok(result)
    }

    /// Extend a called allele with the selected reference's suffix.
    /// Keep both byte arrays in the original JVM.
    fn extendAllele<'j>(
        env: &mut JNIEnv<'j>,
        a: &JObject,
        extra: i32,
        bases: &jni::objects::JByteArray,
    ) -> JniResult<JObject<'j>> {
        if extra <= 0 {
            return env.new_local_ref(a);
        }
        let old = jni::objects::JByteArray::from(invoke!(env, a, "getBases", "()[B", &[])?.l()?);
        let old = env.auto_local(old);
        let len = env.get_array_length(&*old)?;
        let new = env
            .call_static_method(
                "java/util/Arrays",
                "copyOf",
                "([BI)[B",
                &[(&*old).into(), len.wrapping_add(extra).into()],
            )?
            .l()?;
        let new = env.auto_local(new);
        let start = env.get_array_length(bases)? - extra;
        env.call_static_method(
            "java/lang/System",
            "arraycopy",
            "(Ljava/lang/Object;ILjava/lang/Object;II)V",
            &[
                bases.into(),
                start.into(),
                (&*new).into(),
                len.into(),
                extra.into(),
            ],
        )?;
        env.call_static_method(
            ALLELE,
            "create",
            "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
            &[(&*new).into(), false.into()],
        )?
        .l()
    }

    pub fn remapAlleles<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        refAllele: &JObject,
    ) -> JniResult<JObject<'j>> {
        use jni::objects::JByteArray;
        let vc_ref = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let vc_ref = env.auto_local(vc_ref);
        let bases = JByteArray::from(invoke!(env, refAllele, "getBases", "()[B", &[])?.l()?);
        let bases = env.auto_local(bases);
        let len = env.get_array_length(&*bases)?;
        let old = JByteArray::from(invoke!(env, &*vc_ref, "getBases", "()[B", &[])?.l()?);
        let old = env.auto_local(old);
        let extra = len - env.get_array_length(&*old)?;
        if extra < 0 {
            env.throw_new(
                "java/lang/IllegalStateException",
                "the wrong reference was selected",
            )?;
            return Err(jni::errors::Error::JavaException);
        }
        let out = start_list(env, vc, refAllele)?;
        let alt = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        let alt = env.auto_local(alt);
        let constants = AlleleConstants::new(env)?;
        ALTERNATES.for_each(env, &alt, |env, a| {
            if invoke!(env, a, "isSymbolic", "()Z", &[])?.z()?
                || env.is_same_object(a, constants.span_del())?
                || !invoke!(env, a, "isCalled", "()Z", &[])?.z()?
                || extra == 0
            {
                return add(env, &out, a);
            }
            let extended = extendAllele(env, a, extra, &bases)?;
            let extended = env.auto_local(extended);
            add(env, &out, &extended)
        })?;
        Ok(out)
    }

    pub fn nonSymbolicAlleles<'j>(
        env: &mut JNIEnv<'j>,
        alleles: &JObject,
    ) -> JniResult<JObject<'j>> {
        let out = env.new_object("java/util/ArrayList", "()V", &[])?;
        MERGED.for_each(env, alleles, |env, a| {
            if !invoke!(env, a, "isSymbolic", "()Z", &[])?.z()? {
                add(env, &out, a)?;
            }
            Ok(())
        })?;
        Ok(out)
    }

    /// One original variant and its remapped alleles in merge order.
    pub struct VCWithNewAlleles<'j> {
        pub vc: JObject<'j>,
        pub newAlleles: JObject<'j>,
        pub isSpanningEvent: bool,
    }

    // For one private, decoded GenomicsDB record the selected REF can be
    // the very same object. In [REF, <NON_REF>] the extension length is
    // then zero and the only alternate is symbolic. Remapping is an
    // identity and all consumers of this private list are read-only.
    fn reference_block_alleles<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        reference: &JObject,
    ) -> JniResult<Option<JObject<'j>>> {
        if invoke!(env, vc, "getNAlleles", "()I", &[])?.i()? != 2 {
            return Ok(None);
        }
        let original = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let first = invoke!(env, &original, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
        if !env.is_same_object(&first, reference)? {
            return Ok(None);
        }
        let constants = AlleleConstants::new(env)?;
        if invoke!(env, &original, "indexOf", "(Ljava/lang/Object;)I", &[constants.non_ref().into()])?.i()? != 1 {
            return Ok(None);
        }
        Ok(Some(original))
    }
    fn insert(env: &mut JNIEnv, set: &JObject, a: &JObject) -> JniResult<()> {
        invoke!(env, set, "add", "(Ljava/lang/Object;)Z", &[a.into()])?;
        Ok(())
    }
    use jni::objects::{GlobalRef, JString};
    use std::sync::OnceLock;
    /// Owned by one merger. Release it before closing its VM. The canonical
    /// SPAN_DEL is an identity token for the defining HTSJDK class loader.
    #[derive(Default)]
    struct SpanningDeletionAlleles(OnceLock<(usize, GlobalRef, GlobalRef)>);
    impl SpanningDeletionAlleles {
        fn deprecated<'j>(&self, env: &mut JNIEnv<'j>, span: &JObject) -> JniResult<JObject<'j>> {
            let vm = env.get_java_vm()?.get_java_vm_pointer() as usize;
            if let Some((owner, canonical, old)) = self.0.get() {
                if *owner == vm && env.is_same_object(canonical.as_obj(), span)? {
                    return env.new_local_ref(old.as_obj());
                }
            }
            let symbol =
                crate::gatk_vcf_constants::SPANNING_DELETION_SYMBOLIC_ALLELE_NAME_DEPRECATED;
            let text = env.new_string(format!("<{symbol}>"))?;
            let text = env.auto_local(text);
            let value = env
                .call_static_method(
                    ALLELE,
                    "create",
                    "(Ljava/lang/String;Z)Lhtsjdk/variant/variantcontext/Allele;",
                    &[(&*text).into(), false.into()],
                )?
                .l()?;
            if self.0.get().is_none() {
                let _ = self
                    .0
                    .set((vm, env.new_global_ref(span)?, env.new_global_ref(&value)?));
            }
            Ok(value)
        }
    }
    impl VCWithNewAlleles<'_> {
        fn filterAllelesForFinalSet(
            &self,
            env: &mut JNIEnv,
            constants: &AlleleConstants,
            set: &JObject,
        ) -> JniResult<()> {
            MERGED.for_each(env, &self.newAlleles, |env, a| {
                if !invoke!(
                    env,
                    a,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[constants.non_ref().into()]
                )?
                .z()?
                    && !invoke!(env, a, "isReference", "()Z", &[])?.z()?
                    && !(invoke!(env, a, "isSymbolic", "()Z", &[])?.z()?
                        && invoke!(env, &self.vc, "isSymbolic", "()Z", &[])?.z()?)
                    && invoke!(env, a, "isCalled", "()Z", &[])?.z()?
                {
                    insert(env, set, a)?;
                }
                Ok(())
            })
        }
        fn isSpanningDeletion<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            constants: &AlleleConstants,
            symbols: &SpanningDeletionAlleles,
            deprecated: &mut Option<jni::objects::AutoLocal<'j, JObject<'j>>>,
        ) -> JniResult<bool> {
            if self.isSpanningEvent && invoke!(env, &self.vc, "isMixed", "()Z", &[])?.z()? {
                return Ok(true);
            }
            let original = invoke!(env, &self.vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let original = env.auto_local(original);
            if invoke!(
                env,
                &*original,
                "contains",
                "(Ljava/lang/Object;)Z",
                &[constants.span_del().into()]
            )?
            .z()?
            {
                return Ok(true);
            }
            let old = match deprecated {
                Some(v) => v,
                None => {
                    let value = symbols.deprecated(env, constants.span_del())?;
                    deprecated.insert(env.auto_local(value))
                }
            };
            invoke!(
                env,
                &*original,
                "contains",
                "(Ljava/lang/Object;)Z",
                &[(&**old).into()]
            )?
            .z()
        }
        fn isNonSpanningEvent(&self, env: &mut JNIEnv) -> JniResult<bool> {
            Ok(!self.isSpanningEvent && invoke!(env, &self.vc, "isMixed", "()Z", &[])?.z()?)
        }
    }
    /// LinkedHashSet retains the first object for equal alleles and the order
    /// of insertion. Spanning tests use the original VC, not its replacement list.
    pub fn collectTargetAlleles<'j>(
        env: &mut JNIEnv<'j>,
        pairs: &[VCWithNewAlleles],
        reference: &JObject,
        removeNonRefSymbolicAllele: bool,
    ) -> JniResult<JObject<'j>> {
        collect_targets(
            env,
            pairs,
            reference,
            removeNonRefSymbolicAllele,
            &SpanningDeletionAlleles::default(),
        )
    }
    fn collect_targets<'j>(
        env: &mut JNIEnv<'j>,
        pairs: &[VCWithNewAlleles],
        reference: &JObject,
        removeNonRefSymbolicAllele: bool,
        symbols: &SpanningDeletionAlleles,
    ) -> JniResult<JObject<'j>> {
        let set = env.new_object("java/util/LinkedHashSet", "(I)V", &[10.into()])?;
        let set = env.auto_local(set);
        insert(env, &set, reference)?;
        let constants = AlleleConstants::new(env)?;
        for pair in pairs {
            pair.filterAllelesForFinalSet(env, &constants, &set)?
        }
        let mut deprecated = None;
        let mut spanning = false;
        for pair in pairs {
            if pair.isSpanningDeletion(env, &constants, symbols, &mut deprecated)? {
                spanning = true;
                break;
            }
        }
        let mut nonspanning = false;
        for pair in pairs {
            if pair.isNonSpanningEvent(env)? {
                nonspanning = true;
                break;
            }
        }
        if spanning && (nonspanning || !removeNonRefSymbolicAllele) {
            insert(env, &set, constants.span_del())?;
        }
        if !removeNonRefSymbolicAllele {
            insert(env, &set, constants.non_ref())?;
        }
        env.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[(&*set).into()],
        )
    }

    /// The non-somatic branch used by GenotypeGVCFs and CombineGVCFs.
    pub struct GermlineMerger {
        pub callGTAlleles: bool,
    }

    fn sample_name<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        g: &JObject,
        unique: bool,
    ) -> JniResult<JObject<'j>> {
        let name = invoke!(env, g, "getSampleName", "()Ljava/lang/String;", &[])?.l()?;
        if !unique {
            return Ok(name);
        }
        let source = invoke!(env, vc, "getSource", "()Ljava/lang/String;", &[])?.l()?;
        let sb = env.new_object("java/lang/StringBuilder", "()V", &[])?;
        let dot = env.new_string(".")?;
        for value in [&name, dot.as_ref(), &source] {
            invoke!(
                env,
                &sb,
                "append",
                "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
                &[value.into()]
            )?;
        }
        invoke!(env, &sb, "toString", "()Ljava/lang/String;", &[])?.l()
    }

    fn original_alleles<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        g: &JObject,
        remapped: &JObject,
        translate: bool,
    ) -> JniResult<JObject<'j>> {
        let alleles = invoke!(env, g, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        if !translate {
            return Ok(alleles);
        }
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        let it = invoke!(env, &alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let a = env.auto_local(a);
            let index = invoke!(
                env,
                vc,
                "getAlleleIndex",
                "(Lhtsjdk/variant/variantcontext/Allele;)I",
                &[(&*a).into()]
            )?
            .i()?;
            let value = if index >= 0 {
                invoke!(
                    env,
                    remapped,
                    "get",
                    "(I)Ljava/lang/Object;",
                    &[index.into()]
                )?
                .l()?
            } else {
                env.get_static_field(
                    "htsjdk/variant/variantcontext/Allele",
                    "NO_CALL",
                    "Lhtsjdk/variant/variantcontext/Allele;",
                )?
                .l()?
            };
            let value = env.auto_local(value);
            invoke!(
                env,
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*value).into()]
            )?;
        }
        Ok(result)
    }

    // Keep a small, bounded set of immutable genotype maps for common
    // biallelic and multiallelic records. Ploidy alone is not a safe key:
    // different samples may choose different deletions at the same position.
    fn genotype_map(
        env: &mut JNIEnv,
        ploidy: i32,
        indices: &[i32],
    ) -> Result<std::rc::Rc<[i32]>, MappingError> {
        use std::{cell::RefCell, rc::Rc};
        struct Entry {
            ploidy: i32,
            alleles: Vec<i32>,
            map: Rc<[i32]>,
        }
        thread_local! { static MAPS:RefCell<Vec<Entry>>=const{RefCell::new(Vec::new())}; }
        if let Some(map) = MAPS.with(|cache| {
            cache
                .borrow()
                .iter()
                .find(|e| e.ploidy == ploidy && e.alleles == indices)
                .map(|e| Rc::clone(&e.map))
        }) {
            return Ok(map);
        }
        let map: Rc<[i32]> = newToOldGenotypeMap(env, ploidy, indices)
            .map_err(MappingError::Java)?
            .into();
        if indices.len() <= 32 && map.len() <= 4096 {
            MAPS.with(|cache| {
                let mut cache = cache.borrow_mut();
                if cache.len() == 8 {
                    cache.remove(0);
                }
                cache.push(Entry {
                    ploidy,
                    alleles: indices.to_vec(),
                    map: Rc::clone(&map),
                });
            });
        }
        Ok(map)
    }

    fn remap_pl<'j>(
        env: &mut JNIEnv<'j>,
        old: &JIntArray,
        map: &[i32],
    ) -> Result<JIntArray<'j>, MappingError> {
        // At reference-only sites, transfer just PL[0] instead of materializing
        // all original and remapped likelihoods as temporary Rust vectors.
        if map == [0] && !old.is_null() && env.get_array_length(old)? > 0 {
            let mut first = [0];
            env.get_int_array_region(old, 0, &mut first)?;
            let out = env.new_int_array(1)?;
            env.set_int_array_region(&out, 0, &first)?;
            return Ok(out);
        }
        let pls = if old.is_null() {
            None
        } else {
            Some(int_values(env, old)?)
        };
        let values = super::generatePL(pls.as_deref(), Some(map)).map_err(MappingError::Java)?;
        let out = env.new_int_array(values.len() as i32)?;
        env.set_int_array_region(&out, 0, &values)?;
        Ok(out)
    }

    // This cache never crosses a source record or a target allele list.
    // A spanning deletion may pick a different index for every sample.
    struct AlleleMapping {
        can_share: bool,
        shared: Option<Vec<i32>>,
    }

    fn subset(
        env: &mut JNIEnv,
        vc: &JObject,
        sample: &GenotypeView,
        gb: &JObject,
        lists: (&JObject, &JObject, &mut AlleleMapping),
        ploidy: i32,
        constants: &AlleleConstants,
    ) -> Result<(), MappingError> {
        let g = sample.object();
        // FastGenotype's hasPL/hasAD are null checks on these same array
        // getters. Keep their local references for this sample only; read
        // the element values at the original point in the merge.
        let arrays = if sample.fast() {
            Some(sample.arrays(env)?)
        } else {
            None
        };
        let subset = if let Some((pl, ad)) = &arrays {
            !pl.is_null() || !ad.is_null()
        } else {
            invoke!(env, g, "hasPL", "()Z", &[])?.z()?
                || invoke!(env, g, "hasAD", "()Z", &[])?.z()?
        };
        if subset {
            let (remapped, targets, cache) = lists;
            let individual;
            let indices = if let Some(indices) = &cache.shared {
                indices.as_slice()
            } else {
                let position = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
                let (indices, depends_on_sample) =
                    constants.indicesForSample(env, remapped, targets, position, g, false)?;
                if cache.can_share && !depends_on_sample {
                    cache.shared.insert(indices).as_slice()
                } else {
                    individual = indices;
                    individual.as_slice()
                }
            };
            let has_pl = match &arrays {
                Some((pl, _)) => !pl.is_null(),
                None => invoke!(env, g, "hasPL", "()Z", &[])?.z()?,
            };
            if has_pl {
                let map = genotype_map(env, ploidy, indices)?;
                let fetched;
                let old = if let Some((pl, _)) = &arrays {
                    pl
                } else {
                    fetched = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
                    &fetched
                };
                let out = remap_pl(env, old, &map)?;
                invoke!(
                    env,
                    gb,
                    "PL",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&out).into()]
                )?;
            }
            let has_ad = match &arrays {
                Some((_, ad)) => !ad.is_null(),
                None => invoke!(env, g, "hasAD", "()Z", &[])?.z()?,
            };
            if has_ad {
                let fetched;
                let old = if let Some((_, ad)) = &arrays {
                    ad
                } else {
                    fetched = JIntArray::from(invoke!(env, g, "getAD", "()[I", &[])?.l()?);
                    &fetched
                };
                let values =
                    generateAD(&int_values(env, old)?, indices).map_err(MappingError::Java)?;
                let out = env.new_int_array(values.len() as i32)?;
                env.set_int_array_region(&out, 0, &values)?;
                invoke!(
                    env,
                    gb,
                    "AD",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&out).into()]
                )?;
            }
        }
        if exclude_bound(env, sample)? {
            set_alleles(env, gb, g, None)?;
        }
        Ok(())
    }

    // One pinned loader per traversal. Only class objects, method IDs and
    // immutable constants survive the local frame of a merge.
    fn bind<T>(slot: &OnceLock<T>, resolve: impl FnOnce() -> JniResult<T>) -> JniResult<&T> {
        if let Some(value) = slot.get() {
            return Ok(value);
        }
        let _ = slot.set(resolve()?);
        Ok(slot.get().expect("binding initialized"))
    }

    #[derive(Default)]
    struct DepthBindings {
        dp: OnceLock<GlobalRef>,
        reader: OnceLock<DepthReader>,
    }
    struct DepthReader {
        key: GlobalRef,
        fast: GlobalRef,
        integer: GlobalRef,
        string: GlobalRef,
        parse: jni::objects::JStaticMethodID,
        extended: jni::objects::JMethodID,
    }
    impl DepthReader {
        fn new(env: &mut JNIEnv) -> JniResult<Self> {
            env.with_local_frame(8, |env| {
                let key = env.new_string(crate::gatk_vcf_constants::MIN_DP_FORMAT_KEY)?;
                let fast = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
                let integer = env.find_class("java/lang/Integer")?;
                let string = env.find_class("java/lang/String")?;
                let parse =
                    env.get_static_method_id(&integer, "parseInt", "(Ljava/lang/String;)I")?;
                let extended = env.get_method_id(
                    &fast,
                    "getExtendedAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                )?;
                Ok(Self {
                    key: env.new_global_ref(key)?,
                    fast: env.new_global_ref(fast)?,
                    integer: env.new_global_ref(integer)?,
                    string: env.new_global_ref(string)?,
                    parse,
                    extended,
                })
            })
        }

        /// MIN_DP wins even at zero. Preserve the JDK parser, including
        /// NumberFormatException and the conversion of non-string attributes.
        fn getBestDepthValue(&self, env: &mut JNIEnv, gt: &JObject) -> JniResult<i32> {
            let min: &JObject = &self.key;
            // MIN_DP is an extended key. The final FastGenotype inherits
            // getAnyAttribute's fallback to getExtendedAttribute, which
            // already tests presence. Check for an absent key only on
            // null, so that present-null is distinct from missing. Preserve
            // the original virtual call sequence for other implementations.
            let attr = if !gt.is_null() && env.is_instance_of(gt, &self.fast)? {
                // SAFETY: this reader anchors the exact FastGenotype class
                // checked above. Its (String)Object method receives MIN_DP.
                let value = unsafe {
                    env.call_method_unchecked(
                        gt,
                        self.extended,
                        jni::signature::ReturnType::Object,
                        &[jni::objects::JValue::Object(min).as_jni()],
                    )?
                    .l()?
                };
                if value.is_null()
                    && !invoke!(
                        env,
                        gt,
                        "hasExtendedAttribute",
                        "(Ljava/lang/String;)Z",
                        &[min.into()]
                    )?
                    .z()?
                {
                    let depth = invoke!(env, gt, "getDP", "()I", &[])?.i()?;
                    return Ok(if depth == -1 { 0 } else { depth });
                }
                value
            } else {
                if !invoke!(
                    env,
                    gt,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[min.into()]
                )?
                .z()?
                {
                    return if invoke!(env, gt, "hasDP", "()Z", &[])?.z()? {
                        invoke!(env, gt, "getDP", "()I", &[])?.i()
                    } else {
                        Ok(0)
                    };
                }
                invoke!(
                    env,
                    gt,
                    "getAnyAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[min.into()]
                )?
                .l()?
            };
            let attr = env.auto_local(attr);
            // String.toString() returns the same final String instance.
            let converted;
            let text: &JObject = if !attr.is_null() && env.is_instance_of(&*attr, &self.string)? {
                &attr
            } else {
                let value = invoke!(env, &*attr, "toString", "()Ljava/lang/String;", &[])?.l()?;
                converted = env.auto_local(value);
                &converted
            };
            // SAFETY: the live Integer class anchors this exact static
            // (String)int method. Both paths supply a String reference.
            unsafe {
                env.call_static_method_unchecked(
                    &self.integer,
                    self.parse,
                    jni::signature::ReturnType::Primitive(jni::signature::Primitive::Int),
                    &[jni::objects::JValue::Object(text).as_jni()],
                )?
            }
            .i()
        }
    }
    pub fn getBestDepthValue(env: &mut JNIEnv, gt: &JObject) -> JniResult<i32> {
        DepthReader::new(env)?.getBestDepthValue(env, gt)
    }

    pub fn calculateVCDepth(env: &mut JNIEnv, vc: &JObject) -> JniResult<i32> {
        calculate_depth(env, vc, &DepthBindings::default(), None)
    }

    fn calculate_depth(
        env: &mut JNIEnv,
        vc: &JObject,
        bindings: &DepthBindings,
        samples: Option<&[JObject]>,
    ) -> JniResult<i32> {
        let dp = bind(&bindings.dp, || {
            let key = env.new_string("DP")?;
            let key = env.auto_local(key);
            env.new_global_ref(&*key)
        })?
        .as_obj();
        if invoke!(
            env,
            vc,
            "hasAttribute",
            "(Ljava/lang/String;)Z",
            &[dp.into()]
        )?
        .z()?
        {
            return invoke!(
                env,
                vc,
                "getAttributeAsInt",
                "(Ljava/lang/String;I)I",
                &[dp.into(), 0.into()]
            )?
            .i();
        }
        if let Some(samples) = samples {
            // The full iterator already ran, in order, on this private decoded
            // context. Read MIN_DP only here, after merging and the INFO/DP test.
            let reader = bind(&bindings.reader, || DepthReader::new(env))?;
            return samples.iter().try_fold(0i32, |depth, gt| {
                Ok(depth.wrapping_add(reader.getBestDepthValue(env, gt)?))
            });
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
        let it = invoke!(env, &*gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        let reader = bind(&bindings.reader, || DepthReader::new(env))?;
        let mut depth = 0i32;
        crate::annotation_values::for_each_genotype_iterator(env, &it, |env, gt| {
            depth = depth.wrapping_add(reader.getBestDepthValue(env, gt)?);
            Ok(true)
        })?;
        Ok(depth)
    }

    enum ReferenceBlock {
        Keep,
        KeepPrivate,
        RetainForCleanup,
        CheckRemapped,
        Confirmed,
    }

    // GenotypesContext and ArrayList have different add() bindings.
    fn add_genotype(env: &mut JNIEnv, result: &JObject, g: &JObject) -> JniResult<()> {
        invoke!(env, result, "add", "(Ljava/lang/Object;)Z", &[g.into()])?;
        Ok(())
    }

    // Private, diploid FastGenotypes with a sole REF target. The normal merge
    // would keep the same called alleles and only shorten PL to [PL[0]].
    // That field is removed before any hom-ref annotation or output.
    fn reusable_reference(env: &mut JNIEnv, sample: &GenotypeView) -> JniResult<bool> {
        let (pl, ad) = sample.arrays(env)?;
        let pl = env.auto_local(pl);
        let ad = env.auto_local(ad);
        Ok(ad.is_null()
            && !pl.is_null()
            && env.get_array_length(&*pl)? == 3
            && sample.quality(env)? > 0
            && sample.is_hom_ref(env)?)
    }

    // Only a private [REF, <NON_REF>] record with a single retained REF
    // and no requested site output can discard its genotype completely.
    // Subsetting a diploid to REF reads PL[0] if PL is present. AD[0]
    // is zero-padded, and GT/GQ assignment cannot affect any output.
    // Leave an empty PL to the normal loop to report the original error.
    fn skip_reference_genotype(
        env: &mut JNIEnv,
        sample: &GenotypeView,
        mode: &ReferenceBlock,
    ) -> JniResult<bool> {
        if matches!(mode, ReferenceBlock::Confirmed) {
            let pl = sample.pl(env)?;
            let pl = env.auto_local(pl);
            return Ok(pl.is_null() || env.get_array_length(&*pl)? > 0);
        }
        reusable_reference(env, sample)
    }

    impl GermlineMerger {
        pub fn mergeRefConfidenceGenotypes<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            samplesAreUniquified: bool,
            useRemappedAllelesForGenotyping: bool,
        ) -> Result<JObject<'j>, MappingError> {
            let result = env
                .call_static_method(
                    "htsjdk/variant/variantcontext/GenotypesContext",
                    "create",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[],
                )?
                .l()?;
            self.append_genotypes(
                env,
                vc,
                remapped,
                targets,
                &result,
                (samplesAreUniquified, useRemappedAllelesForGenotyping, ReferenceBlock::Keep, None),
            )?;
            Ok(result)
        }

        /// Adjacent genotype and depth steps of the non-somatic merge loop.
        /// The output must be merge's private, fresh GenotypesContext. Discard
        /// it on any error. Appending directly avoids an intermediate context
        /// and addAll, while still calculating depth from the input VC only
        /// after all genotypes of this VC were successfully merged.
        pub fn mergeGenotypesAndDepth(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            output: &JObject,
            flags: (bool, bool),
        ) -> Result<i32, MappingError> {
            self.append_genotypes(env, vc, remapped, targets, output, (flags.0, flags.1, ReferenceBlock::Keep, None))?;
            Ok(calculateVCDepth(env, vc)?)
        }

        fn append_genotypes<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            result: &JObject,
            flags: (bool, bool, ReferenceBlock, Option<SomaticHeader<'_>>),
        ) -> Result<Option<Vec<JObject<'j>>>, MappingError> {
            let (samplesAreUniquified, useRemappedAllelesForGenotyping, discard_ref, somatic_header) = flags;
            let mut mapping = AlleleMapping {
                can_share: !matches!(discard_ref, ReferenceBlock::Keep),
                shared: None,
            };
            // getMaxPloidy populates the HTSJDK context's lazy cache.
            invoke!(env, vc, "getMaxPloidy", "(I)I", &[2.into()])?;
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let it = invoke!(env, &gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            // reference_block_alleles already checked the full list in
            // the common case. Retain the original lookup for remapped
            // records and resolve constants before any ordinary subsetting.
            let mut constants = None;
            let retain_reference = matches!(discard_ref, ReferenceBlock::RetainForCleanup);
            let reference_block = match &discard_ref {
                ReferenceBlock::Confirmed | ReferenceBlock::RetainForCleanup => true,
                other => {
                    let alleles = AlleleConstants::new(env)?;
                    let confirmed = matches!(other, ReferenceBlock::CheckRemapped)
                        && invoke!(env, remapped, "size", "()I", &[])?.i()? == 2
                        && invoke!(
                            env, remapped, "indexOf", "(Ljava/lang/Object;)I",
                            &[alleles.non_ref().into()]
                        )?.i()? == 1;
                    constants = Some(alleles);
                    confirmed
                }
            };
            // The private single-REF path usually consumes the entire block.
            // Bind iterator methods once and release the two array references
            // per sample without opening a nested builder frame for each one.
            // Stop at the first exceptional shape so the ordinary loop handles
            // it in place, without revisiting any preceding genotypes.
            let mut pending = None;
            if reference_block {
                // Only private GenomicsDB REF blocks enter here. getMaxPloidy
                // has decoded the HTSJDK context. Its iterator reads the same
                // ArrayList on each pass and this path never modifies it.
                // Bound retained locals within the per-record 32-slot frame.
                const MAX_LOCALS: usize = 16;
                let mut samples = Some(Vec::with_capacity(MAX_LOCALS));
                let done = crate::annotation_values::for_each_local_genotype(env, &it, |env, g| {
                    let sample = GenotypeView::new(env, &g)?;
                    if sample.fast() && sample.ploidy(env)? == 2
                        && skip_reference_genotype(env, &sample, &discard_ref)?
                    {
                        if retain_reference {
                            add_genotype(env, result, &g)?;
                        }
                        if let Some(saved) = &mut samples {
                            if saved.len() < MAX_LOCALS {
                                saved.push(g.forget());
                            } else {
                                samples = None;
                            }
                        }
                        return Ok(true);
                    }
                    pending = Some(g.forget());
                    Ok(false)
                })?;
                if done {
                    return Ok(samples);
                }
            }
            let constants = match constants {
                Some(constants) => constants,
                None => AlleleConstants::new(env)?,
            };
            let linked = AlleleList::new(env)?;
            let builder_class = env.find_class("htsjdk/variant/variantcontext/GenotypeBuilder")?;
            let copy = env.get_method_id(
                &builder_class,
                "<init>",
                "(Lhtsjdk/variant/variantcontext/Genotype;)V",
            )?;
            while pending.is_some() || invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(128, |env| -> Result<(), MappingError> {
                    let first = pending.take();
                    let g = match &first {
                        Some(g) => env.new_local_ref(g)?,
                        None => invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?,
                    };
                    let sample = GenotypeView::new(env, &g)?;
                    let fast = sample.fast();
                    let name = if samplesAreUniquified || !fast {
                        Some(sample_name(env, vc, &g, samplesAreUniquified)?)
                    } else {
                        None
                    };
                    let ploidy = sample.ploidy(env)?;
                    if reference_block && first.is_none() && fast && ploidy == 2
                        && skip_reference_genotype(env, &sample, &discard_ref)?
                    {
                        if retain_reference {
                            add_genotype(env, result, &g)?;
                        }
                        return Ok(());
                    }
                    // SAFETY: copy is the Genotype copy constructor on the
                    // anchored builder class. The context contains Genotypes.
                    let gb = unsafe {
                        env.new_object_unchecked(
                            &builder_class,
                            copy,
                            &[jni::objects::JValue::Object(&g).as_jni()],
                        )?
                    };
                    if let Some(header) = somatic_header {
                        mergeSomaticGenotype(env, header, vc, &g, &gb, (remapped, targets), &constants)?;
                    } else {
                        subset(env, vc, &sample, &gb, (remapped, targets, &mut mapping), ploidy, &constants)?;
                    }
                    // The constructor already copied an unmodified FastGenotype name.
                    if let Some(name) = name {
                        invoke!(
                            env,
                            &gb,
                            "name",
                            "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&name).into()]
                        )?;
                    }
                    if fast && !useRemappedAllelesForGenotyping {
                        // With unchanged alleles the temporary copy would provide
                        // exactly these same values. Neither assignment mode uses
                        // the transient PL-to-GL vector produced by FastGenotype.
                        let best_match = self.callGTAlleles && should_call_bound(env, &sample)?;
                        makeGenotypeCall(env, ploidy, &gb, best_match, targets, &sample, &linked)?;
                    } else {
                        let alleles = original_alleles(
                            env,
                            vc,
                            &g,
                            remapped,
                            useRemappedAllelesForGenotyping,
                        )?;
                        let best_match = self.callGTAlleles && should_call_bound(env, &sample)?;
                        // Preserve argument evaluation, including any HTSJDK PL
                        // decoding failure, even though neither assignment uses GLs.
                        if invoke!(env, &g, "hasLikelihoods", "()Z", &[])?.z()? {
                            let gl = invoke!(
                                env,
                                &g,
                                "getLikelihoods",
                                "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                                &[]
                            )?
                            .l()?;
                            invoke!(env, gl, "getAsVector", "()[D", &[])?;
                        }
                        let original = builder(env, &g)?;
                        invoke!(
                            env,
                            &original,
                            "alleles",
                            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&alleles).into()]
                        )?;
                        let original = make(env, &original)?;
                        let original = GenotypeView::new(env, &original)?;
                        makeGenotypeCall(
                            env, ploidy, &gb, best_match, targets, &original, &linked,
                        )?;
                    }
                    let merged = make(env, &gb)?;
                    add_genotype(env, result, &merged)?;
                    Ok(())
                })?;
            }
            Ok(None)
        }
    }

    // The merger belongs to one traversal. Bind only invariant Java constants
    // here. Headers, genotype values and remapped lists are read afresh.
    #[derive(Clone, Copy)]
    struct SomaticHeader<'a> {
        header: &'a JObject<'a>,
        fields: &'a OnceLock<SomaticFields>,
    }

    struct SomaticFields {
        retained: [GlobalRef; 4],
        af: GlobalRef,
        moved: [GlobalRef; 6],
        count_a: GlobalRef,
        string: GlobalRef,
    }

    impl SomaticFields {
        fn new(env: &mut JNIEnv) -> JniResult<Self> {
            let field = |id: &str| env.new_global_ref(env.new_string(id)?);
            let retained = [
                field(keys::ORIGINAL_CONTIG_MISMATCH_KEY)?,
                field(keys::HAPLOTYPE_CALLER_PHASING_GT_KEY)?,
                field(keys::HAPLOTYPE_CALLER_PHASING_ID_KEY)?,
                field("PS")?,
            ];
            let af = field(keys::ALLELE_FRACTION_KEY)?;
            let moved = [
                field(keys::TUMOR_LOG_10_ODDS_KEY)?,
                field(keys::SOMATIC_QUALITY_KEY)?,
                field(keys::MEDIAN_MAPPING_QUALITY_KEY)?,
                field(keys::MEDIAN_BASE_QUALITY_KEY)?,
                field(keys::MEDIAN_READ_POSITON_KEY)?,
                field(keys::MEDIAN_FRAGMENT_LENGTH_KEY)?,
            ];
            let count = env.get_static_field(
                "htsjdk/variant/vcf/VCFHeaderLineCount", "A", "Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
            )?.l()?;
            let string = env.find_class("java/lang/String")?;
            Ok(Self {
                retained, af, moved,
                count_a: env.new_global_ref(count)?,
                string: env.new_global_ref(string)?,
            })
        }
    }

    fn setPerSampleSomaticAttributes(
        env: &mut JNIEnv,
        header: &JObject,
        vc: &JObject,
        indices: &[i32],
        g: &JObject,
        gb: &JObject,
        field: (&SomaticFields, &JObject),
    ) -> Result<(), MappingError> {
        let (fields, key) = field;
        let format = invoke!(env, g, "hasExtendedAttribute", "(Ljava/lang/String;)Z", &[key.into()])?.z()?;
        if !format && !invoke!(env, vc, "hasAttribute", "(Ljava/lang/String;)Z", &[key.into()])?.z()? {
            return Ok(());
        }
        env.with_local_frame(24,|env|->Result<(),MappingError>{
        let line=if format{
           invoke!(env,header,"getFormatHeaderLine","(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",&[key.into()])?.l()?
        }else{
           invoke!(env,header,"getInfoHeaderLine","(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",&[key.into()])?.l()?
        };
        if line.is_null(){
          let (kind,method)=if format{("VCFFormatHeaderLine","getFormatHeaderLine")}else{("VCFInfoHeaderLine","getInfoHeaderLine")};
          return Err(MappingError::Java(format!("java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.{kind}.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.{method}(String)\" is null")));
        }
        let count=invoke!(env,&line,"getCountType","()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",&[])?.l()?;
        let value=if format{
           invoke!(env,g,"getAnyAttribute","(Ljava/lang/String;)Ljava/lang/Object;",&[key.into()])?.l()?
        }else{
           invoke!(env,vc,"getAttribute","(Ljava/lang/String;)Ljava/lang/Object;",&[key.into()])?.l()?
        };
        // For Number=A with only REF, remapALengthList allocates a fresh
        // ArrayList and iterates zero times. Splitting a final String on ','
        // cannot affect that result. Keep the original conversions for arrays
        // and other objects, including their cast and validation failures.
        let string: &jni::objects::JClass = fields.string.as_obj().into();
        let selected = if indices.len() == 1 && env.is_same_object(&count, fields.count_a.as_obj())?
            && !value.is_null() && env.is_instance_of(&value, string)? {
            env.new_object("java/util/ArrayList", "()V", &[])?
        } else {
            let original = crate::variant_context_getters::attributeToList(env, &value)?;
            super::generateAnnotationValueVector(env, &count, &original, indices)?
        };
        if !selected.is_null(){
           invoke!(env,gb,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[key.into(),(&selected).into()])?;
        }
        Ok(())
      })
    }

    /// Somatic branch of mergeRefConfidenceGenotypes. The original GVCF may
    /// store a per-sample value in FORMAT or, before combining, in INFO.
    fn mergeSomaticGenotype(
        env: &mut JNIEnv,
        somatic: SomaticHeader<'_>,
        vc: &JObject,
        g: &JObject,
        gb: &JObject,
        lists: (&JObject, &JObject),
        constants: &AlleleConstants,
    ) -> Result<(), MappingError> {
        use crate::{
            allele_subsetting_utils::{generateAF, subsetAD},
            variant_context_getters::getAttributeAsDoubleArray,
        };
        let (remapped, targets) = lists;
        invoke!(
            env,
            gb,
            "noAttributes",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[]
        )?;
        let dp = if invoke!(env, g, "hasDP", "()Z", &[])?.z()? {
            let n = invoke!(env, g, "getDP", "()I", &[])?.i()?;
            invoke!(
                env,
                gb,
                "DP",
                "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[n.into()]
            )?;
            Some(n)
        } else {
            None
        };
        if somatic.fields.get().is_none() {
            let _ = somatic.fields.set(SomaticFields::new(env)?);
        }
        let fields = somatic.fields.get().expect("somatic fields initialized");
        for id in &fields.retained {
            let key = id.as_obj();
            if invoke!(
                env,
                g,
                "hasExtendedAttribute",
                "(Ljava/lang/String;)Z",
                &[key.into()]
            )?
            .z()?
            {
                let val = invoke!(
                    env,
                    g,
                    "getExtendedAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[key.into()]
                )?
                .l()?;
                invoke!(env,gb,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[key.into(),(&val).into()])?;
            }
        }
        let pos = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let indices = constants.indices(env, remapped, targets, pos, g, false)?;
        if invoke!(env, g, "hasAD", "()Z", &[])?.z()? {
            subsetAD(env, g, gb, &indices).map_err(MappingError::BadInput)?;
        } else if let Some(dp) = dp {
            let arr = env.new_int_array(indices.len() as i32)?;
            env.set_int_array_region(&arr, 0, &[dp])?;
            invoke!(
                env,
                gb,
                "AD",
                "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&arr).into()]
            )?;
        }
        let key = fields.af.as_obj();
        let af = if invoke!(
            env,
            g,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[key.into()]
        )?
        .z()?
        {
            let raw = getAttributeAsDoubleArray(env, g, keys::ALLELE_FRACTION_KEY, 0.0)
                .map_err(MappingError::BadInput)?;
            let values =
                generateAF(raw.as_deref().unwrap_or(&[0.0]), &indices).map_err(MappingError::Java)?;
            let arr = env.new_double_array(values.len() as i32)?;
            env.set_double_array_region(&arr, 0, &values)?;
            Some(arr)
        } else if (invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
            || invoke!(env, g, "isNoCall", "()Z", &[])?.z()?)
            && {
                let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
                invoke!(env, alts, "size", "()I", &[])?.i()? == 1
            }
        {
            Some(env.new_double_array(indices.len() as i32 - 1)?)
        } else {
            None
        };
        if let Some(value) = af {
            invoke!(
                env,
                gb,
                "attribute",
                "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[key.into(), (&value).into()]
            )?;
        }
        for field in &fields.moved {
            setPerSampleSomaticAttributes(env, somatic.header, vc, &indices, g, gb, (fields, field.as_obj()))?;
        }
        if invoke!(env, vc, "filtersWereApplied", "()Z", &[])?.z()? {
            let samples = invoke!(env, vc, "getSampleNames", "()Ljava/util/Set;", &[])?.l()?;
            if invoke!(env, samples, "size", "()I", &[])?.i()? == 1
                && !invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
            {
                let filters = invoke!(env, vc, "getFilters", "()Ljava/util/Set;", &[])?.l()?;
                if !invoke!(env, &filters, "isEmpty", "()Z", &[])?.z()? {
                    let list = env.new_object(
                        "java/util/ArrayList",
                        "(Ljava/util/Collection;)V",
                        &[(&filters).into()],
                    )?;
                    invoke!(
                        env,
                        gb,
                        "filters",
                        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&list).into()]
                    )?;
                }
            }
        }
        Ok(())
    }

    use crate::gatk_vcf_constants as keys;
    use jni::errors::Error;
    const OWNER: &str =
        "org.broadinstitute.hellbender.tools.walkers.ReferenceConfidenceVariantContextMerger";
    #[derive(Clone, Copy)]
    pub struct MergeOptions<'a, 'j> {
        pub header: &'a JObject<'j>,
        pub requestedReducibleKeys: &'a JObject<'j>,
        pub removeNonRefSymbolicAllele: bool,
        pub samplesAreUniquified: bool,
        pub useRemappedAllelesForGenotyping: bool,
    }
    /// One germline traversal, including the Java merger's per-instance one-shot warnings.
    pub struct ReferenceConfidenceVariantContextMerger {
        germline: GermlineMerger,
        pub(crate) somaticInput: Option<(crate::genotype_gvcfs_engine::SomaticThresholds, i32)>,
        symbols: SpanningDeletionAlleles,
        somatic_fields: OnceLock<SomaticFields>,
        interval_bindings: OnceLock<MergeBindings>,
        invalid: OnceLock<()>,
        missing_header: OnceLock<()>,
        as_warning: OnceLock<()>,
    }

    use crate::variant_annotator_engine::{combineAnnotations, Bucket};
    fn warn(env: &mut JNIEnv, once: &OnceLock<()>, message: &str) -> Result<(), MappingError> {
        if once.set(()).is_ok() {
            crate::logging_utils::log(env, OWNER, "warn", message)
                .map_err(|e| MappingError::Java(e.1))?;
        }
        Ok(())
    }
    fn text(env: &mut JNIEnv, s: &JObject) -> JniResult<String> {
        Ok(env.get_string(<&JString>::from(s))?.into())
    }
    fn put(env: &mut JNIEnv, map: &JObject, key: &str, value: &JObject) -> JniResult<()> {
        let k = env.new_string(key)?;
        let old = invoke!(
            env,
            map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&k).into(), value.into()]
        )?
        .l()?;
        env.delete_local_ref(k)?;
        env.delete_local_ref(old)
    }
    fn removeStaleAttributesAfterMerge(
        env: &mut JNIEnv,
        attributes: &JObject,
        buckets: &[Bucket],
    ) -> JniResult<()> {
        for key in [
            "AC",
            "AF",
            "AN",
            keys::MLE_ALLELE_COUNT_KEY,
            keys::MLE_ALLELE_FREQUENCY_KEY,
            "END",
            keys::EVENT_COUNT_IN_HAPLOTYPE_KEY,
            keys::EVENT_COUNT_IN_REGION_KEY,
        ] {
            // Only input keys and the synthesized DP can be present. Keep the
            // full removal pass for raw annotations that may emit other keys.
            if !buckets.iter().any(|b| b.raw || b.key == key) {
                continue;
            }
            let k = env.new_string(key)?;
            let old = invoke!(
                env,
                attributes,
                "remove",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&k).into()]
            )?
            .l()?;
            env.delete_local_ref(k)?;
            env.delete_local_ref(old)?;
        }
        Ok(())
    }
    fn mergeAttributes<'j>(
        env: &mut JNIEnv<'j>,
        depth: i32,
        targets: &JObject,
        requested: &JObject,
        buckets: &[Bucket],
    ) -> Result<JObject<'j>, MappingError> {
        // This map never escapes before builder.attributes(). It contains
        // only String keys, and no reduction iterates it. Populate the final
        // sorted map in place, preserving the order of all reductions.
        let attrs = env.new_object("java/util/TreeMap", "()V", &[])?;
        combineAnnotations(env, targets, requested, buckets, &attrs)?;
        for b in buckets.iter().filter(|b| !b.raw) {
            let size = invoke!(env, &b.values, "size", "()I", &[])?.i()?;
            if size > 0 {
                env.with_local_frame(8, |env| -> JniResult<()> {
                    // The buckets are private and consumed here. Sort the boxed
                    // values in JDK natural order and take the upper median.
                    if size > 1 {
                        env.call_static_method(
                            "java/util/Collections",
                            "sort",
                            "(Ljava/util/List;)V",
                            &[(&b.values).into()],
                        )?;
                    }
                    let value = invoke!(
                        env,
                        &b.values,
                        "get",
                        "(I)Ljava/lang/Object;",
                        &[(size / 2).into()]
                    )?
                    .l()?;
                    put(env, &attrs, &b.key, &value)
                })?;
            }
        }
        if depth > 0 {
            let dp = env.new_string(depth.to_string())?;
            put(env, &attrs, "DP", &dp)?;
        }
        removeStaleAttributesAfterMerge(env, &attrs, buckets)?;
        Ok(attrs)
    }
    struct EmptyConstructor {
        name: &'static str,
        binding: OnceLock<(GlobalRef, jni::objects::JMethodID)>,
    }
    impl EmptyConstructor {
        fn new(name: &'static str) -> Self {
            Self {
                name,
                binding: OnceLock::new(),
            }
        }
        fn create<'j>(&self, env: &mut JNIEnv<'j>) -> JniResult<JObject<'j>> {
            let (class, init) = bind(&self.binding, || {
                let cls = env.find_class(self.name)?;
                let init = env.get_method_id(&cls, "<init>", "()V")?;
                Ok((env.new_global_ref(cls)?, init))
            })?;
            // SAFETY: the live class owns this zero-argument constructor.
            // The resulting builder is always fresh.
            unsafe { env.new_object_unchecked(class, *init, &[]) }
        }
    }
    struct MergeBindings {
        depth: DepthBindings,
        discarded: OnceLock<DiscardedBlockMethods>,
        variant_builder: EmptyConstructor,
        genotypes: OnceLock<(GlobalRef, jni::objects::JStaticMethodID)>,
    }

    impl MergeBindings {
        fn new() -> Self {
            Self {
                depth: DepthBindings::default(),
                discarded: OnceLock::new(),
                variant_builder: EmptyConstructor::new(
                    "htsjdk/variant/variantcontext/VariantContextBuilder",
                ),
                genotypes: OnceLock::new(),
            }
        }
        fn new_genotypes<'j>(&self, env: &mut JNIEnv<'j>) -> JniResult<JObject<'j>> {
            let (class, create) = bind(&self.genotypes, || {
                let cls = env.find_class("htsjdk/variant/variantcontext/GenotypesContext")?;
                let create = env.get_static_method_id(
                    &cls,
                    "create",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                )?;
                Ok((env.new_global_ref(cls)?, create))
            })?;
            // SAFETY: this class anchors create()GenotypesContext. The call
            // takes no parameters and returns a new context at every locus.
            unsafe {
                env.call_static_method_unchecked(
                    class,
                    *create,
                    jni::signature::ReturnType::Object,
                    &[],
                )?
                .l()
            }
        }

    }

    // Private DB records are decoded by HTSJDK. Keep the two declaring
    // classes live, and validate each receiver before using the cached IDs.
    struct DiscardedBlockMethods {
        context: GlobalRef,
        fast: GlobalRef,
        end: GlobalRef,
        integer_end: OnceLock<bool>,
        get: jni::objects::JMethodID,
        ploidy: jni::objects::JMethodID,
        pl: jni::objects::JMethodID,
    }
    impl DiscardedBlockMethods {
        fn new(env: &mut JNIEnv) -> JniResult<Self> {
            let context = env.find_class("htsjdk/variant/variantcontext/GenotypesContext")?;
            let fast = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
            let end = env.new_string("END")?;
            Ok(Self {
                end: env.new_global_ref(end)?,
                integer_end: OnceLock::new(),
                get: env.get_method_id(&context, "get", "(I)Lhtsjdk/variant/variantcontext/Genotype;")?,
                ploidy: env.get_method_id(&fast, "getPloidy", "()I")?,
                pl: env.get_method_id(&fast, "getPL", "()[I")?,
                context: env.new_global_ref(context)?,
                fast: env.new_global_ref(fast)?,
            })
        }

        // The input header and requested annotation set are fixed for the
        // traversal. A normal scalar END is removed after merge. Missing
        // headers, raw annotations and malformed values need the full path
        // for diagnostics, including the original ordering of warnings.
        fn removable_end(
            &self, env: &mut JNIEnv, attrs: &JObject, options: &MergeOptions, reader: &DepthReader,
        ) -> JniResult<bool> {
            let key = self.end.as_obj();
            let value = invoke!(env, attrs, "get", "(Ljava/lang/Object;)Ljava/lang/Object;", &[key.into()])?.l()?;
            if value.is_null() {
                return Ok(false);
            }
            let integer = bind(&self.integer_end, || {
                if invoke!(env, options.requestedReducibleKeys, "contains", "(Ljava/lang/Object;)Z", &[key.into()])?.z()? {
                    return Ok(false);
                }
                let line = invoke!(env, options.header, "getInfoHeaderLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;", &[key.into()])?.l()?;
                if line.is_null() {
                    return Ok(false);
                }
                let ty = invoke!(env, &line, "getType", "()Lhtsjdk/variant/vcf/VCFHeaderLineType;", &[])?.l()?;
                let name = invoke!(env, &ty, "name", "()Ljava/lang/String;", &[])?.l()?;
                Ok(text(env, &name)? == "Integer")
            })?;
            if !integer {
                return Ok(false);
            }
            if env.is_instance_of(&value, &reader.integer)? {
                return Ok(true);
            }
            if !env.is_instance_of(&value, &reader.string)? {
                return Ok(false);
            }
            // SAFETY: Integer.parseInt(String)I is the same parser used by
            // Integer.valueOf(String) and the receiver above is a String.
            let parsed = unsafe {
                env.call_static_method_unchecked(&reader.integer, reader.parse,
                    jni::signature::ReturnType::Primitive(jni::signature::Primitive::Int),
                    &[jni::objects::JValue::Object(&value).as_jni()])
            };
            match parsed {
                Ok(_) => Ok(true),
                Err(Error::JavaException) => {
                    let thrown = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&thrown, "java/lang/NumberFormatException")? {
                        return Ok(false);
                    }
                    env.throw(thrown)?;
                    Err(Error::JavaException)
                }
                Err(e) => Err(e),
            }
        }
    }

    impl MergeBindings {
        // With no ID and only optional END, dropping <NON_REF> leaves no downstream
        // record or annotation to build. Still decode in full, validate
        // PL before MIN_DP, and preserve all normal error paths.
        fn discard_reference(&self, env: &mut JNIEnv, vc: &JObject, options: &MergeOptions) -> JniResult<bool> {
            use jni::signature::{Primitive, ReturnType};
            let attrs = invoke!(env, vc, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
            let size = invoke!(env, &attrs, "size", "()I", &[])?.i()?;
            if size > 1 || invoke!(env, vc, "hasID", "()Z", &[])?.z()? {
                return Ok(false);
            }
            let ids = bind(&self.discarded, || DiscardedBlockMethods::new(env))?;
            let reader = bind(&self.depth.reader, || DepthReader::new(env))?;
            if size == 1 && !ids.removable_end(env, &attrs, options, reader)? {
                return Ok(false);
            }
            invoke!(env, vc, "getMaxPloidy", "(I)I", &[2.into()])?;
            let gs = invoke!(env, vc, "getGenotypes", "()Lhtsjdk/variant/variantcontext/GenotypesContext;", &[])?.l()?;
            let n = invoke!(env, &gs, "size", "()I", &[])?.i()?;
            // The enclosing 96-slot frame also has to fit the general
            // fallback. Bound the local references retained for depth.
            const LIMIT: usize = 32;
            if n as usize > LIMIT {
                return Ok(false);
            }
            if !env.is_instance_of(&gs, &ids.context)? {
                return Ok(false);
            }
            let mut samples = std::array::from_fn::<_, LIMIT, _>(|_| JObject::null());
            let samples = &mut samples[..n as usize];
            for (i, sample) in samples.iter_mut().enumerate() {
                // SAFETY: the checked context implements get(int)Genotype.
                *sample = unsafe {
                    env.call_method_unchecked(&gs, ids.get, ReturnType::Object,
                        &[jni::objects::JValue::Int(i as i32).as_jni()])?.l()?
                };
                if sample.is_null() || !env.is_instance_of(&*sample, &ids.fast)? {
                    return Ok(false);
                }
                // SAFETY: these no-argument getters belong to the checked
                // final FastGenotype and return int and int[] respectively.
                let pl = unsafe {
                    let int = ReturnType::Primitive(Primitive::Int);
                    if env.call_method_unchecked(&*sample, ids.ploidy, int, &[])?.i()? != 2 {
                        return Ok(false);
                    }
                    env.call_method_unchecked(&*sample, ids.pl, ReturnType::Array, &[])?.l()?
                };
                let pl = env.auto_local(JIntArray::from(pl));
                if !pl.is_null() && env.get_array_length(&*pl)? == 0 {
                    return Ok(false);
                }
            }
            // The INFO check ruled out an overriding site DP. Read all
            // sample depths in order. Only the discarded sum is unneeded.
            for sample in samples {
                reader.getBestDepthValue(env, sample)?;
            }
            Ok(true)
        }
    }

    impl ReferenceConfidenceVariantContextMerger {
        pub fn new(callGTAlleles: bool) -> Self {
            Self {
                germline: GermlineMerger { callGTAlleles },
                somaticInput: None,
                symbols: Default::default(),
                somatic_fields: OnceLock::new(),
                interval_bindings: OnceLock::new(),
                invalid: OnceLock::new(),
                missing_header: OnceLock::new(),
                as_warning: OnceLock::new(),
            }
        }
        fn parseNumericInfoAttributeValue(
            &self,
            env: &mut JNIEnv,
            header: &JObject,
            key: &JObject,
            string: &JObject,
            bucket: &Bucket,
        ) -> Result<bool, MappingError> {
            let info = invoke!(
                env,
                header,
                "getInfoHeaderLine",
                "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                &[key.into()]
            )?
            .l()?;
            let float = if info.is_null() {
                warn(env,&self.missing_header,&format!("At least one attribute was found ({}) for which there is no corresponding header line",bucket.key))?;
                text(env, string)?.contains('.')
            } else {
                let kind = invoke!(
                    env,
                    &info,
                    "getType",
                    "()Lhtsjdk/variant/vcf/VCFHeaderLineType;",
                    &[]
                )?
                .l()?;
                let name = invoke!(env, kind, "name", "()Ljava/lang/String;", &[])?.l()?;
                match text(env, &name)?.as_str() {
                    "Float" => true,
                    "Integer" => false,
                    _ => return Ok(false),
                }
            };
            let (class, sig) = if float {
                ("java/lang/Double", "(Ljava/lang/String;)Ljava/lang/Double;")
            } else {
                (
                    "java/lang/Integer",
                    "(Ljava/lang/String;)Ljava/lang/Integer;",
                )
            };
            match env.call_static_method(class, "valueOf", sig, &[string.into()]) {
                Ok(v) => {
                    add(env, &bucket.values, &v.l()?)?;
                    Ok(true)
                }
                Err(Error::JavaException) => {
                    let error = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&error, "java/lang/NumberFormatException")? {
                        return Ok(false);
                    }
                    env.throw(error)?;
                    Err(Error::JavaException.into())
                }
                Err(e) => Err(e.into()),
            }
        }
        fn addReferenceConfidenceAttributes<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            pair: &VCWithNewAlleles,
            header: &JObject,
            reducible: &JObject,
            buckets: &mut Vec<Bucket<'j>>,
        ) -> Result<(), MappingError> {
            let attrs = invoke!(env, &pair.vc, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
            let attrs = env.auto_local(attrs);
            let entries = invoke!(env, &*attrs, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
            let entries = env.auto_local(entries);
            let iter = invoke!(env, &*entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            let iter = env.auto_local(iter);
            while invoke!(env, &*iter, "hasNext", "()Z", &[])?.z()? {
                let entry = invoke!(env, &*iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let entry = env.auto_local(entry);
                let key = invoke!(env, &*entry, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
                let key = env.auto_local(key);
                let name = text(env, &key)?;
                if matches!(
                    name.as_str(),
                    keys::TUMOR_LOG_10_ODDS_KEY
                        | "SQ"
                        | keys::POPULATION_AF_KEY
                        | keys::MEDIAN_MAPPING_QUALITY_KEY
                        | keys::MEDIAN_BASE_QUALITY_KEY
                        | keys::MEDIAN_READ_POSITON_KEY
                        | keys::MEDIAN_FRAGMENT_LENGTH_KEY
                ) {
                    continue;
                }
                let bucket = if let Some(b) = buckets.iter_mut().find(|b| b.key == name) {
                    b
                } else {
                    let raw = invoke!(
                        env,
                        reducible,
                        "contains",
                        "(Ljava/lang/Object;)Z",
                        &[(&*key).into()]
                    )?
                    .z()?;
                    buckets.push(Bucket {
                        key: name,
                        values: env.new_object("java/util/ArrayList", "()V", &[])?,
                        raw,
                        remapped: Vec::new(),
                    });
                    buckets.last_mut().unwrap()
                };
                if bucket.raw {
                    crate::allele_specific_annotation_data::check_reference(env, &pair.newAlleles)?;
                    if !matches!(
                        bucket.key.as_str(),
                        keys::RAW_MAPPING_QUALITY_WITH_DEPTH_KEY | keys::RAW_GENOTYPE_COUNT_KEY
                    ) {
                        bucket.remapped.push(env.new_local_ref(&pair.newAlleles)?);
                    }
                }
                env.with_local_frame(24,|env|->Result<(),MappingError>{
                    if bucket.raw{
                        let values=invoke!(env,&pair.vc,"getAttributeAsList","(Ljava/lang/String;)Ljava/util/List;",&[(&*key).into()])?.l()?;
                        let delimiter=env.new_string(",")?;
                        let joiner=env.new_object("java/util/StringJoiner","(Ljava/lang/CharSequence;)V",&[(&delimiter).into()])?;
                        static RAW:AlleleTraversal=AlleleTraversal::new();
                        RAW.for_each(env,&values,|env,item|{
                            let s=invoke!(env,item,"toString","()Ljava/lang/String;",&[])?.l()?;
                            let same=invoke!(env,&joiner,"add","(Ljava/lang/CharSequence;)Ljava/util/StringJoiner;",&[(&s).into()])?.l()?;
                            env.delete_local_ref(same)?;
                            env.delete_local_ref(s)
                        })?;
                        let raw=invoke!(env,&joiner,"toString","()Ljava/lang/String;",&[])?.l()?;
                        add(env,&bucket.values,&raw)?;
                        return Ok(())
                    }
                    let value=invoke!(env,&*entry,"getValue","()Ljava/lang/Object;",&[])?.l()?;
                    let s=invoke!(env,value,"toString","()Ljava/lang/String;",&[])?.l()?;
                    let value=text(env,&s)?;
                    let valid=if value.contains(','){
                        let mut valid=true;
                        for v in value.split(['[',',',']']).filter(|s|!s.is_empty()){
                            valid=env.with_local_frame(8,|env|{
                                let piece=env.new_string(v)?;
                                self.parseNumericInfoAttributeValue(env,header,&key,&piece,bucket)
                            })?;
                            if !valid{break}
                        }
                        valid
                    }else{self.parseNumericInfoAttributeValue(env,header,&key,&s,bucket)?};
                    if !valid{
                        if self.invalid.get().is_none(){
                            let contig=invoke!(env,&pair.vc,"getContig","()Ljava/lang/String;",&[])?.l()?;
                            let pos=invoke!(env,&pair.vc,"getStart","()I",&[])?.i()?;
                            let attr=invoke!(env,&*entry,"toString","()Ljava/lang/String;",&[])?.l()?;
                            let msg=format!("Detected invalid annotations: When trying to merge variant contexts at location {}:{} the annotation {} was not a numerical value and was ignored",text(env,&contig)?,pos,text(env,&attr)?);
                            warn(env,&self.invalid,&msg)?;
                        }
                        if bucket.key.starts_with(keys::ALLELE_SPECIFIC_ANNOTATION_PREFIX){
                            warn(env,&self.as_warning,&format!("Reducible annotation '{}' detected, add -G StandardAnnotation -G AS_StandardAnnotation to the command to annotate in the final VC with this annotation.",bucket.key))?;
                        }
                    }
                    Ok(())
                })?;
            }
            Ok(())
        }

        /// Germline merge. The header and requested reducible key set come from
        /// the active input and annotation configuration, not from VCF contents.
        pub fn merge<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vcs: &JObject,
            loc: &JObject,
            refBase: &JObject,
            options: MergeOptions,
        ) -> Result<JObject<'j>, MappingError> {
            self.mergeAt(env, vcs, MergeLocus::Locatable(loc, refBase), options, MergeInput::External)
                .map(|record| record.unwrap_or_default())
        }
        pub(crate) fn mergeInterval<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vcs: &JObject,
            loc: &crate::simple_interval::SimpleInterval,
            base: i8,
            options: MergeOptions,
            input: MergeInput,
        ) -> Result<Option<JObject<'j>>, MappingError> {
            self.mergeAt(env, vcs, MergeLocus::Interval(loc, base), options, input)
        }
        fn mergeAt<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vcs: &JObject,
            loc: MergeLocus,
            options: MergeOptions,
            input: MergeInput,
        ) -> Result<Option<JObject<'j>>, MappingError> {
            let private_db = input != MergeInput::External && self.somaticInput.is_none();
            let direct = input == MergeInput::DatabaseRecord;
            let variants_only = direct || input == MergeInput::DatabaseVariants;
            let mut omitted = false;
            let record = env.with_local_frame_returning_local(96,|env| -> Result<_, MappingError> {
                let first = if direct {
                    env.new_local_ref(vcs)?
                } else {
                    crate::allele_subsetting_utils::nonempty(env,vcs)?;
                    invoke!(env,vcs,"get","(I)Ljava/lang/Object;",&[0.into()])?.l()?
                };
                let source=invoke!(env,&first,"getSource","()Ljava/lang/String;",&[])?.l()?;
                // For a private singleton the reference-selection traversal
                // and the merge traversal read the very same object and start.
                // Keep the full comparison of reference alleles for overlaps.
                let private_count = if direct {
                    Some(1)
                } else if private_db {
                    Some(invoke!(env,vcs,"size","()I",&[])?.i()?)
                } else { None };
                let singleton = private_count == Some(1);
                let spanning = singleton && !direct &&
                    loc.getStart(env)? != invoke!(env,&first,"getStart","()I",&[])?.i()?;
                let reference = if singleton && !spanning {
                    let allele = invoke!(env,&first,"getReference",
                        "()Lhtsjdk/variant/variantcontext/Allele;",&[])?.l()?;
                    if !allele.is_null() {
                        allele
                    } else if direct {
                        let list = env.call_static_method(
                            "java/util/Collections", "singletonList", "(Ljava/lang/Object;)Ljava/util/List;",
                            &[vcs.into()],
                        )?.l()?;
                        loc.reference(env, &list)?
                    } else {
                        loc.reference(env, vcs)?
                    }
                } else if spanning {
                    match loc {
                        MergeLocus::Interval(_, base) => createReferenceAllele(env, base)?,
                        MergeLocus::Locatable(..) => loc.reference(env,vcs)?,
                    }
                } else {
                    loc.reference(env,vcs)?
                };
                if reference.is_null(){return Ok(reference)}
                let count = match private_count {
                    Some(n) => n,
                    None => invoke!(env,vcs,"size","()I",&[])?.i()?,
                };
                let mut pairs=Vec::with_capacity(count as usize);
                let somatic = self.somaticInput.is_some();
                // The native germline traversal has a single HTSJDK loader.
                // Keep only method IDs, their owning classes and immutable
                // depth keys. Caller-supplied Locatable objects and somatic
                // inputs retain the per-call resolution path.
                let bindings = if !somatic && matches!(loc, MergeLocus::Interval(..)) {
                    Some(self.interval_bindings.get_or_init(MergeBindings::new))
                } else {
                    None
                };
                let mut sole_reference = false;
                let mut sawPassSample = false;
                let aggregatedFilters = if somatic {
                    env.new_object("java/util/HashSet", "()V", &[])?
                } else { JObject::null() };
                let it = if singleton { JObject::null() } else {
                    invoke!(env,vcs,"iterator","()Ljava/util/Iterator;",&[])?.l()?
                };
                let mut one = singleton.then_some(first);
                loop {
                    let (vc,isSpanningEvent) = if let Some(vc) = one.take() {
                        (vc, spanning)
                    } else {
                        if singleton || !invoke!(env,&it,"hasNext","()Z",&[])?.z()? { break; }
                        let vc=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
                        let spans=loc.getStart(env)?!=invoke!(env,&vc,"getStart","()I",&[])?.i()?;
                        (vc, spans)
                    };
                    let newAlleles=env.with_local_frame_returning_local(24,|env|{
                        if private_db && count == 1 && !isSpanningEvent
                            && options.removeNonRefSymbolicAllele
                        {
                            if let Some(alleles) = reference_block_alleles(env, &vc, &reference)? {
                                sole_reference = true;
                                return Ok(alleles);
                            }
                        }
                        if isSpanningEvent{replaceWithNoCallsAndDels(env,&vc,somatic)}else{remapAlleles(env,&vc,&reference)}
                    })?;
                    if somatic && invoke!(env,&vc,"filtersWereApplied","()Z",&[])?.z()? {
                        if invoke!(env,&vc,"isFiltered","()Z",&[])?.z()? {
                            let filters=invoke!(env,&vc,"getFilters","()Ljava/util/Set;",&[])?.l()?;
                            invoke!(env,&aggregatedFilters,"addAll","(Ljava/util/Collection;)Z",&[(&filters).into()])?;
                            env.delete_local_ref(filters)?;
                        } else {
                            sawPassSample=true;
                        }
                    }
                    pairs.push(VCWithNewAlleles{vc,newAlleles,isSpanningEvent});
                }
                let targets = if sole_reference {
                    // Neither allele can be a spanning deletion. Preserve
                    // HTSJDK's lazy type computation in isNonSpanningEvent.
                    pairs[0].isNonSpanningEvent(env)?;
                    if direct && self.germline.callGTAlleles
                        && !options.samplesAreUniquified && !options.useRemappedAllelesForGenotyping
                        && !invoke!(env, &reference, "isSymbolic", "()Z", &[])?.z()?
                        && invoke!(env, &reference, "length", "()I", &[])?.i()? == 1
                    {
                        if let Some(bindings) = bindings {
                            if bindings.discard_reference(env, &pairs[0].vc, &options)? {
                                omitted = true;
                                return Ok(JObject::null());
                            }
                        }
                    }
                    let list = env.new_object("java/util/ArrayList", "(I)V", &[1.into()])?;
                    add(env, &list, &reference)?;
                    list
                } else {
                    collect_targets(env,&pairs,&reference,options.removeNonRefSymbolicAllele,&self.symbols)?
                };
                // The set is private and only needed once the first ID is seen.
                let mut ids=JObject::null();
                let mut depth=0i32;
                let mut buckets=Vec::new();
                let genotypes = match bindings {
                    Some(bindings) => bindings.new_genotypes(env)?,
                    None => env.call_static_method("htsjdk/variant/variantcontext/GenotypesContext","create","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?,
                };
                for pair in &pairs{
                    let add_depth=env.with_local_frame(32,|env|{
                        // With only the reference left HTSJDK isVariant() is false
                        // and isMonomorphicInSamples() short-circuits to true.
                        // No output or downstream annotation can use these calls.
                        let discard_ref = if !somatic && variants_only && pairs.len() == 1 && !pair.isSpanningEvent
                            && self.germline.callGTAlleles && options.removeNonRefSymbolicAllele
                            && !options.samplesAreUniquified && !options.useRemappedAllelesForGenotyping
                        {
                            if sole_reference {
                                ReferenceBlock::Confirmed
                            } else if invoke!(env,&targets,"size","()I",&[])?.i()? == 1 {
                                ReferenceBlock::CheckRemapped
                            } else {
                                ReferenceBlock::KeepPrivate
                            }
                        } else if private_db && sole_reference && self.germline.callGTAlleles
                            && !options.samplesAreUniquified && !options.useRemappedAllelesForGenotyping
                        {
                            // A single [REF, <NON_REF>] record, same REF object,
                            // no other targets. regenotypeVC cannot enter the
                            // polymorphic path. Cleanup always removes PL.
                            ReferenceBlock::RetainForCleanup
                        } else if private_db {
                            ReferenceBlock::KeepPrivate
                        } else {
                            ReferenceBlock::Keep
                        };
                        let samples = self.germline.append_genotypes(env,&pair.vc,&pair.newAlleles,&targets,&genotypes,
                            (options.samplesAreUniquified,options.useRemappedAllelesForGenotyping,discard_ref,
                             somatic.then_some(SomaticHeader { header: options.header, fields: &self.somatic_fields })))?;
                        Ok::<_, MappingError>(match bindings {
                            Some(bindings) => calculate_depth(env, &pair.vc, &bindings.depth, samples.as_deref())?,
                            None => calculateVCDepth(env, &pair.vc)?,
                        })
                    })?;
                    depth=depth.wrapping_add(add_depth);
                    if private_db {
                        if pair.isSpanningEvent { continue; }
                    } else if loc.getStart(env)?!=invoke!(env,&pair.vc,"getStart","()I",&[])?.i()?{continue}
                    if invoke!(env,&pair.vc,"hasID","()Z",&[])?.z()?{
                        let id=invoke!(env,&pair.vc,"getID","()Ljava/lang/String;",&[])?.l()?;
                        if ids.is_null() {
                            ids=env.new_object("java/util/LinkedHashSet","(I)V",&[1.into()])?;
                        }
                        insert(env,&ids,&id)?;
                        env.delete_local_ref(id)?;
                    }
                    self.addReferenceConfidenceAttributes(env,pair,options.header,options.requestedReducibleKeys,&mut buckets)?;
                }
                // A single concrete base, no alternate, no remaining genotype,
                // and no INFO reduction other than dropping END. At this point
                // genotype validation, depth parsing and INFO diagnostics have
                // all run. No DP or ID can make the site polymorphic. Elide
                // the temporary TreeMap and VariantContext which regenotypeVC
                // would immediately discard in variants-only traversal.
                if private_db && variants_only && sole_reference && ids.is_null()
                    && buckets.iter().all(|b| !b.raw && b.key == "END")
                    && invoke!(env, &genotypes, "size", "()I", &[])?.i()? == 0
                    && !invoke!(env, &reference, "isSymbolic", "()Z", &[])?.z()?
                    && invoke!(env, &reference, "length", "()I", &[])?.i()? == 1
                {
                    omitted = true;
                    return Ok(JObject::null());
                }
                let attributes=mergeAttributes(env,depth,&targets,options.requestedReducibleKeys,&buckets)?;
                let id=if ids.is_null(){JObject::from(env.new_string(".")?)}else{
                    let sep=env.new_string(",")?;
                    env.call_static_method("java/lang/String","join","(Ljava/lang/CharSequence;Ljava/lang/Iterable;)Ljava/lang/String;",&[(&sep).into(),(&ids).into()])?.l()?
                };
                let b = match bindings {
                    Some(bindings) => bindings.variant_builder.create(env)?,
                    None => env.new_object("htsjdk/variant/variantcontext/VariantContextBuilder","()V",&[])?,
                };
                invoke!(env,&b,"source","(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&source).into()])?;
                invoke!(env,&b,"id","(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&id).into()])?;
                invoke!(env,&b,"alleles","(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&targets).into()])?;
                let chr=loc.getContig(env)?;
                invoke!(env,&b,"chr","(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&chr).into()])?;
                let start=loc.getStart(env)?;
                invoke!(env,&b,"start","(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[i64::from(start).into()])?;
                // computeEndFromAlleles only reads this list. For a
                // non-symbolic singleton REF, filtering is the identity.
                let filtered;
                let non_symbolic = if sole_reference && !invoke!(env,&reference,"isSymbolic","()Z",&[])?.z()? {
                    &targets
                } else {
                    filtered=nonSymbolicAlleles(env,&targets)?;
                    &filtered
                };
                let start=loc.getStart(env)?;
                let end=loc.getStart(env)?;
                invoke!(env,&b,"computeEndFromAlleles","(Ljava/util/List;II)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[non_symbolic.into(),start.into(),end.into()])?;
                invoke!(env,&b,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&genotypes).into()])?;
                invoke!(env,&b,"unfiltered","()Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[])?;
                invoke!(env,&b,"attributes","(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&attributes).into()])?;
                // HTSJDK CommonInfo.NO_LOG10_PERROR
                invoke!(env,&b,"log10PError","(D)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[1.0f64.into()])?;
                if somatic {
                    if invoke!(env,&aggregatedFilters,"isEmpty","()Z",&[])?.z()? || sawPassSample {
                        invoke!(env,&b,"passFilters","()Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[])?;
                    } else {
                        invoke!(env,&b,"filters","(Ljava/util/Set;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&aggregatedFilters).into()])?;
                    }
                }
                Ok(invoke!(env,&b,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?)
            })?;
            Ok((!omitted).then_some(record))
        }
    }
}
