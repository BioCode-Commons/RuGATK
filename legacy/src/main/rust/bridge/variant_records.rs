//! Rust transport for VCFFileReader from the pinned GATK release.
#![allow(non_snake_case)] // Match the Java adapter method names.
use crate::reference_jvm::{diagnostic, nio_path, with_jvm};
use jni::{
    errors::Result as JniResult,
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};
use std::io::{self, BufWriter, Write};

fn text(env: &mut JNIEnv, string: JObject) -> JniResult<String> {
    let result = env.get_string(&JString::from(string))?.into();
    Ok(result)
}

fn object<'a>(
    env: &mut JNIEnv<'a>,
    target: &JObject,
    method: &str,
    signature: &str,
) -> JniResult<JObject<'a>> {
    env.call_method(target, method, signature, &[])?.l()
}

fn string(env: &mut JNIEnv, target: &JObject, method: &str) -> JniResult<String> {
    let s = object(env, target, method, "()Ljava/lang/String;")?;
    text(env, s)
}

fn flag(env: &mut JNIEnv, target: &JObject, method: &str) -> JniResult<bool> {
    env.call_method(target, method, "()Z", &[])?.z()
}

fn each(
    env: &mut JNIEnv,
    collection: &JObject,
    mut visit: impl FnMut(&mut JNIEnv, &JObject) -> JniResult<()>,
) -> JniResult<()> {
    let it = object(env, collection, "iterator", "()Ljava/util/Iterator;")?;
    while flag(env, &it, "hasNext")? {
        env.with_local_frame(32, |env| {
            let item = object(env, &it, "next", "()Ljava/lang/Object;")?;
            visit(env, &item)
        })?;
    }
    Ok(())
}

fn value(env: &mut JNIEnv, attr: &JObject) -> JniResult<String> {
    let mut parts = Vec::new();
    let class = env.get_object_class(attr)?;
    if env.is_instance_of(attr, "java/util/List")? {
        each(env, attr, |env, item| {
            parts.push(value(env, item)?);
            Ok(())
        })?;
    } else if flag(env, class.as_ref(), "isArray")? {
        let class = "java/lang/reflect/Array";
        let len = env
            .call_static_method(class, "getLength", "(Ljava/lang/Object;)I", &[attr.into()])?
            .i()?;
        for i in 0..len {
            parts.push(env.with_local_frame(16, |env| {
                let item = env
                    .call_static_method(
                        class,
                        "get",
                        "(Ljava/lang/Object;I)Ljava/lang/Object;",
                        &[attr.into(), i.into()],
                    )?
                    .l()?;
                value(env, &item)
            })?);
        }
    } else {
        return string(env, attr, "toString");
    }
    Ok(parts.join(","))
}

fn genotypeValue(
    env: &mut JNIEnv,
    variant: &JObject,
    genotype: &JObject,
    key: &str,
    java_key: &JObject,
) -> JniResult<String> {
    if key == "GT" {
        if genotype.is_null() || !flag(env, genotype, "isAvailable")? {
            return Ok("~".into());
        }
        let sep = if flag(env, genotype, "isPhased")? {
            "|"
        } else {
            "/"
        };
        let alleles = object(env, genotype, "getAlleles", "()Ljava/util/List;")?;
        let mut gt = Vec::new();
        each(env, &alleles, |env, allele| {
            gt.push(if flag(env, allele, "isNoCall")? {
                ".".into()
            } else {
                env.call_method(
                    variant,
                    "getAlleleIndex",
                    "(Lhtsjdk/variant/variantcontext/Allele;)I",
                    &[allele.into()],
                )?
                .i()?
                .to_string()
            });
            Ok(())
        })?;
        return Ok(gt.join(sep));
    }
    if genotype.is_null()
        || !env
            .call_method(
                genotype,
                "hasAnyAttribute",
                "(Ljava/lang/String;)Z",
                &[java_key.into()],
            )?
            .z()?
    {
        return Ok(".".into());
    }
    let attr = env
        .call_method(
            genotype,
            "getAnyAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[java_key.into()],
        )?
        .l()?;
    if attr.is_null() {
        return Ok(".".into());
    }
    value(env, &attr)
}

const VCF_ENCODER: &str = "htsjdk/variant/vcf/VCFEncoder";

/// addGenotypeData reads decoded genotypes in header order (unlike encode, which
/// can copy lazy VCF text). Only these primary fields have the protocol's syntax.
fn encode_primary_genotypes(
    env: &mut JNIEnv,
    encoder: &JObject,
    variant: &JObject,
    keys: &JObject,
    names: &[String],
    samples: &JObjectArray,
    sample_names: &JObject,
) -> JniResult<Option<String>> {
    if names.first().map(String::as_str) != Some("GT")
        || !names
            .iter()
            .all(|key| matches!(key.as_str(), "GT" | "AD" | "DP" | "GQ" | "PL"))
    {
        return Ok(None);
    }
    // VCFEncoder substitutes a newly constructed missing genotype when a sample
    // is absent. The protocol uses '~', so leave those records to the general path.
    let present = object(env, variant, "getSampleNames", "()Ljava/util/Set;")?;
    if !env
        .call_method(
            &present,
            "containsAll",
            "(Ljava/util/Collection;)Z",
            &[sample_names.into()],
        )?
        .z()?
    {
        return Ok(None);
    }
    let alleles = env
        .call_static_method(
            VCF_ENCODER,
            "buildAlleleStrings",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/Map;",
            &[variant.into()],
        )?
        .l()?;
    let map_count = env.call_method(&alleles, "size", "()I", &[])?.i()?;
    let allele_count = env.call_method(variant, "getNAlleles", "()I", &[])?.i()?;
    // The map must contain one entry per distinct allele, plus the no-call allele.
    if map_count.checked_sub(1) != Some(allele_count) {
        return Ok(None);
    }
    let builder = env.new_object("java/lang/StringBuilder", "()V", &[])?;
    let appended = env.call_method(
        encoder,
        "addGenotypeData",
        "(Lhtsjdk/variant/variantcontext/VariantContext;Ljava/util/Map;Ljava/util/List;Ljava/lang/StringBuilder;)V",
        &[variant.into(), (&alleles).into(), keys.into(), (&builder).into()],
    );
    match appended {
        Ok(_) => {}
        Err(jni::errors::Error::JavaException) => {
            // The general path can represent genotypes rejected by VCFEncoder.
            let exception = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&exception, "java/lang/RuntimeException")? {
                return Ok(None);
            }
            env.throw(exception)?;
            return Err(jni::errors::Error::JavaException);
        }
        Err(error) => return Err(error),
    }
    let encoded = string(env, &builder, "toString")?;
    // GQAccessor computes min(99, getGQ()). Recover the uncapped value from
    // each decoded genotype whose encoded GQ is 99. AD/PL write integer arrays
    // verbatim; DP and missing scalar values use the same -1 sentinel.
    let Some(gq_index) = names.iter().position(|k| k == "GQ") else {
        return Ok(Some(encoded));
    };
    let mut out = String::with_capacity(encoded.len());
    for (i, sample) in encoded.split('\t').skip(1).enumerate() {
        out.push('\t');
        if sample.split(':').nth(gq_index) != Some("99") {
            out.push_str(sample);
            continue;
        }
        let original = env.with_local_frame(8, |env| -> JniResult<i32> {
            let sample = env.get_object_array_element(samples, i as i32)?;
            let genotype = env
                .call_method(
                    variant,
                    "getGenotype",
                    "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/Genotype;",
                    &[(&sample).into()],
                )?
                .l()?;
            env.call_method(&genotype, "getGQ", "()I", &[])?.i()
        })?;
        if original == 99 {
            out.push_str(sample);
            continue;
        }
        for (j, field) in sample.split(':').enumerate() {
            if j > 0 {
                out.push(':');
            }
            if j == gq_index {
                out.push_str(&original.to_string());
            } else {
                out.push_str(field);
            }
        }
    }
    Ok(Some(out))
}

fn record(
    env: &mut JNIEnv,
    variant: &JObject,
    header: &JObject,
    samples: &JObjectArray,
    sample_count: i32,
    encoder: Option<&JObject>,
    sample_names: &JObject,
) -> JniResult<String> {
    let mut row = Vec::with_capacity(sample_count as usize + 9);
    row.push(string(env, variant, "getContig")?);
    row.push(
        env.call_method(variant, "getStart", "()I", &[])?
            .i()?
            .to_string(),
    );
    row.push(string(env, variant, "getID")?);
    let reference = object(
        env,
        variant,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
    )?;
    row.push(string(env, &reference, "getDisplayString")?);
    let alternates = object(env, variant, "getAlternateAlleles", "()Ljava/util/List;")?;
    let mut alt = Vec::new();
    each(env, &alternates, |env, allele| {
        alt.push(string(env, allele, "getDisplayString")?);
        Ok(())
    })?;
    row.push(if alt.is_empty() {
        ".".into()
    } else {
        alt.join(",")
    });
    let quality = env
        .call_method(variant, "getPhredScaledQual", "()D", &[])?
        .d()?;
    let formatted = env
        .call_static_method(
            "java/lang/Double",
            "toString",
            "(D)Ljava/lang/String;",
            &[quality.into()],
        )?
        .l()?;
    row.push(text(env, formatted)?);
    row.push(if !flag(env, variant, "filtersWereApplied")? {
        ".".into()
    } else if flag(env, variant, "isFiltered")? {
        let filters = object(env, variant, "getFilters", "()Ljava/util/Set;")?;
        let mut names = Vec::new();
        each(env, &filters, |env, filter| {
            names.push(string(env, filter, "toString")?);
            Ok(())
        })?;
        names.join(";")
    } else {
        "PASS".into()
    });
    let attrs = object(env, variant, "getAttributes", "()Ljava/util/Map;")?;
    let entries = object(env, &attrs, "entrySet", "()Ljava/util/Set;")?;
    let mut info = Vec::new();
    each(env, &entries, |env, entry| {
        let key = object(env, entry, "getKey", "()Ljava/lang/Object;")?;
        let mut field = text(env, key)?;
        let attr = object(env, entry, "getValue", "()Ljava/lang/Object;")?;
        if !(env.is_instance_of(&attr, "java/lang/Boolean")? && flag(env, &attr, "booleanValue")?) {
            field.push('=');
            field.push_str(&value(env, &attr)?);
        }
        info.push(field);
        Ok(())
    })?;
    row.push(if info.is_empty() {
        ".".into()
    } else {
        info.join(";")
    });
    if sample_count > 0 {
        let keys = env
            .call_method(
                variant,
                "calcVCFGenotypeKeys",
                "(Lhtsjdk/variant/vcf/VCFHeader;)Ljava/util/List;",
                &[header.into()],
            )?
            .l()?;
        let mut names = Vec::new();
        each(env, &keys, |env, key| {
            names.push(string(env, key, "toString")?);
            Ok(())
        })?;
        if let Some(encoder) = encoder {
            if let Some(columns) = encode_primary_genotypes(
                env,
                encoder,
                variant,
                &keys,
                &names,
                samples,
                sample_names,
            )? {
                row.push(names.join(":"));
                let mut line = row.join("\t");
                line.push_str(&columns);
                return Ok(line);
            }
        }
        if names.is_empty() {
            names.push("GT".into());
        }
        let java_keys = names
            .iter()
            .map(|key| env.new_string(key).map(JObject::from))
            .collect::<JniResult<Vec<_>>>()?;
        row.push(names.join(":"));
        for i in 0..sample_count {
            row.push(env.with_local_frame(16, |env| -> JniResult<String> {
                let sample = env.get_object_array_element(samples, i)?;
                let gt = env
                    .call_method(
                        variant,
                        "getGenotype",
                        "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/Genotype;",
                        &[(&sample).into()],
                    )?
                    .l()?;
                let mut fields = Vec::with_capacity(names.len());
                for (name, key) in names.iter().zip(&java_keys) {
                    fields.push(
                        env.with_local_frame(32, |env| {
                            genotypeValue(env, variant, &gt, name, key)
                        })?,
                    );
                }
                Ok(fields.join(":"))
            })?);
        }
    }
    Ok(row.join("\t"))
}

fn read(env: &mut JNIEnv, reader: &JObject, out: &mut impl Write) -> Result<(), String> {
    let header = object(
        env,
        reader,
        "getFileHeader",
        "()Lhtsjdk/variant/vcf/VCFHeader;",
    )
    .map_err(|e| diagnostic(env, e))?;
    let version = object(
        env,
        &header,
        "getVCFHeaderVersion",
        "()Lhtsjdk/variant/vcf/VCFHeaderVersion;",
    )
    .map_err(|e| diagnostic(env, e))?;
    if !version.is_null() {
        let name = string(env, &version, "name").map_err(|e| diagnostic(env, e))?;
        if !matches!(name.as_str(), "VCF4_0" | "VCF4_1" | "VCF4_2") {
            let label =
                string(env, &version, "getVersionString").map_err(|e| diagnostic(env, e))?;
            return Err(format!(
                "java.lang.IllegalArgumentException: unsupported VCF transport version: {label}"
            ));
        }
    }
    let mut start = String::from("RuGATK-HTSJDK-variant-1\n##fileformat=VCFv4.2\n");
    let metadata = object(env, &header, "getMetaDataInInputOrder", "()Ljava/util/Set;")
        .map_err(|e| diagnostic(env, e))?;
    each(env, &metadata, |env, line| {
        if matches!(
            string(env, line, "getKey")?.as_str(),
            "INFO" | "FORMAT" | "contig"
        ) {
            start.push_str("##");
            start.push_str(&string(env, line, "toString")?);
            start.push('\n');
        }
        Ok(())
    })
    .map_err(|e| diagnostic(env, e))?;
    start.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    let list = object(env, &header, "getGenotypeSamples", "()Ljava/util/List;")
        .map_err(|e| diagnostic(env, e))?;
    let sample_array = JObjectArray::from(
        object(env, &list, "toArray", "()[Ljava/lang/Object;").map_err(|e| diagnostic(env, e))?,
    );
    let n = env
        .get_array_length(&sample_array)
        .map_err(|e| diagnostic(env, e))?;
    let encoder = if n > 1 {
        Some(
            env.new_object(
                VCF_ENCODER,
                "(Lhtsjdk/variant/vcf/VCFHeader;ZZ)V",
                &[(&header).into(), true.into(), true.into()],
            )
            .map_err(|e| diagnostic(env, e))?,
        )
    } else {
        None
    };
    if n > 0 {
        start.push_str("\tFORMAT");
        each(env, &list, |env, sample| {
            start.push('\t');
            start.push_str(&string(env, sample, "toString")?);
            Ok(())
        })
        .map_err(|e| diagnostic(env, e))?;
    }
    writeln!(out, "{start}").map_err(|e| e.to_string())?;
    let it = object(env, reader, "iterator", "()Ljava/util/Iterator;")
        .map_err(|e| diagnostic(env, e))?;
    while flag(env, &it, "hasNext").map_err(|e| diagnostic(env, e))? {
        let row = env
            .with_local_frame(64, |env| {
                let variant = object(env, &it, "next", "()Ljava/lang/Object;")?;
                record(
                    env,
                    &variant,
                    &header,
                    &sample_array,
                    n,
                    encoder.as_ref(),
                    &list,
                )
            })
            .map_err(|e| diagnostic(env, e))?;
        writeln!(out, "{row}").map_err(|e| e.to_string())?;
    }
    Ok(())
}

pub(super) fn run(args: &[String]) -> Result<(), String> {
    let [input, require_index] = args else {
        return Err("expected VCF path and require-index flag".into());
    };
    with_jvm(|env| {
        let path = nio_path(env, input).map_err(|e| diagnostic(env, e))?;
        let reader = env
            .new_object(
                "htsjdk/variant/vcf/VCFFileReader",
                "(Ljava/nio/file/Path;Z)V",
                &[
                    (&path).into(),
                    require_index.eq_ignore_ascii_case("true").into(),
                ],
            )
            .map_err(|e| diagnostic(env, e))?;
        let mut out = BufWriter::new(io::stdout().lock());
        let result = read(env, &reader, &mut out);
        let flushed = out.flush().map_err(|e| e.to_string());
        let closed = env
            .call_method(&reader, "close", "()V", &[])
            .map(|_| ())
            .map_err(|e| diagnostic(env, e));
        result.and(flushed).and(closed)
    })
}
