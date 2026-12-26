//! VariantContextGetters.attributeToList for native HTSJDK attributes.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute as Value;

pub fn attributeToList(attribute: Value) -> Vec<Value> {
    match attribute {
        Value::Null => Vec::new(),
        Value::List(list) => list,
        Value::Integers(v) => v.into_iter().map(Value::Integer).collect(),
        Value::Doubles(v) => v.into_iter().map(Value::Double).collect(),
        Value::Alleles(v) => v.into_iter().map(Value::Allele).collect(),
        Value::String(text) if text.contains(',') => {
            // Java String.split(",") removes trailing empty fields, but
            // retains interior empty fields. A string without commas is a singleton.
            let fields = text.trim_end_matches(',');
            if fields.is_empty() {
                Vec::new()
            } else {
                fields
                    .split(',')
                    .map(|v| Value::String(v.to_owned()))
                    .collect()
            }
        }
        scalar => vec![scalar],
    }
}
