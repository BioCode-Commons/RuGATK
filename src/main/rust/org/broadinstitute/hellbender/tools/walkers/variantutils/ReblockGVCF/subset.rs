//! ReblockGVCF.subsetAnnotationsIfNecessary with doQualApprox=false
//! and the standard and allele-specific standard annotation groups.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypesContext, VariantAttribute as Value, VariantAttributes, VariantContext,
};
use rupicard_jdk::java::lang::math::round_f64;

pub(super) fn subsetAnnotationsIfNecessary(
    original: &VariantContext,
    keep: &[Allele],
    updated: &GenotypesContext,
    annotationsToKeep: &[String],
) -> HtsResult<Option<VariantAttributes>> {
    if keep.len() == original.getAlleles().len() {
        return Ok(None);
    }
    let indices = keep
        .iter()
        .map(|a| {
            original
                .getAlleles()
                .iter()
                .position(|v| v == a)
                .ok_or_else(|| internal("Invalid allele subset"))
        })
        .collect::<HtsResult<Vec<_>>>()?;
    let mut out = VariantAttributes::new();
    updateMQAnnotations(&mut out, original)?;
    copyInfoAnnotations(&mut out, original, &indices);
    for k in ["AS_VarDP", "QUALapprox"] {
        if let Some(v) = original.getAttribute(k) {
            out.insert(k.into(), v.clone());
        }
    }
    let hasReference = updated
        .get(0)
        .map_err(internal)?
        .getAlleles()
        .iter()
        .any(Allele::isReference);
    let counts = if hasReference { [0, 1, 0] } else { [0, 0, 1] };
    out.insert(
        "RAW_GT_COUNT".into(),
        Value::List(counts.into_iter().map(Value::Integer).collect()),
    );
    for k in annotationsToKeep {
        if let Some(v) = original.getAttribute(k) {
            out.insert(k.clone(), v.clone());
        }
    }
    Ok(Some(out))
}

fn updateMQAnnotations(out: &mut VariantAttributes, vc: &VariantContext) -> HtsResult<()> {
    if vc.hasAttribute("RAW_MQandDP") {
        return Ok(());
    }
    let dp = vc.getAttributeAsInt("DP", 0).map_err(internal)?;
    let mq = if vc.hasAttribute("RAW_MQ") {
        let v = vc.getAttributeAsDouble("RAW_MQ", 0.).map_err(internal)?;
        out.insert("RAW_MQ".into(), Value::Double(v));
        out.insert("MQ_DP".into(), Value::Integer(dp));
        v
    } else {
        let m = vc.getAttributeAsDouble("MQ", 60.).map_err(internal)?;
        m * m * f64::from(dp)
    };
    out.insert(
        "RAW_MQandDP".into(),
        Value::String(format!("{},{}", round_f64(mq) as i32, dp)),
    );
    Ok(())
}

fn copyInfoAnnotations(out: &mut VariantAttributes, vc: &VariantContext, indices: &[usize]) {
    for (key, value) in vc.getAttributes() {
        let empty = match key.as_str() {
            "AC" | "AN" | "AF" | "DP" | "BaseQRankSum" | "MQRankSum" | "MQ" | "RAW_MQandDP"
            | "QD" | "ReadPosRankSum" | "FS" | "SOR" | "AS_BaseQRankSum" | "AS_MQRankSum"
            | "AS_ReadPosRankSum" | "AS_FS" | "AS_SOR" | "AS_MQ" | "AS_QD" => {
                out.insert(key.clone(), value.clone());
                continue;
            }
            "AS_RAW_BaseQRankSum" | "AS_RAW_MQRankSum" | "AS_RAW_ReadPosRankSum" => "",
            "AS_QUALapprox" | "AS_QUAL" => "0",
            "AS_RAW_MQ" => "0.00",
            "AS_SB_TABLE" => "0,0",
            _ => continue,
        };
        let mut raw = value.to_string();
        if raw.starts_with('[') && raw.ends_with(']') {
            raw = raw[1..raw.len() - 1]
                .chars()
                .filter(|v| !v.is_ascii_whitespace())
                .collect()
        }
        let values = raw.split('|').collect::<Vec<_>>();
        let mut subset = indices
            .iter()
            .map(|&i| values.get(i).copied().unwrap_or(""))
            .collect::<Vec<_>>();
        if let Some(i) = indices.last() {
            if vc.getAlleles()[*i] == Allele::NON_REF_ALLELE {
                if let Some(v) = subset.last_mut() {
                    *v = empty
                }
            }
        }
        out.insert(key.clone(), Value::String(subset.join("|")));
    }
}
