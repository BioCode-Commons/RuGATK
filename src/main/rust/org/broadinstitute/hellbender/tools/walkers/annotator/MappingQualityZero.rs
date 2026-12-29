//! Count reads with zero mapping quality across all samples. The read-backed
//! entry and the JVM overlay share the zero predicate, key and format.
#![allow(non_snake_case)]
pub fn annotate(is_variant: bool, has_likelihoods: bool) -> bool {
    is_variant && has_likelihoods
}

fn accepts_read(mapping_quality: i32) -> bool {
    mapping_quality == 0
}

/// Every Java int has one of these three signs. The zero predicate is
/// constant within each class, so one native evaluation per sign suffices.
/// A primitive bit test then consumes each virtual getter's actual result.
pub fn accepted_signs() -> i32 {
    [-1, 0, 1]
        .into_iter()
        .enumerate()
        .fold(0, |mask, (index, value)| {
            mask | (i32::from(accepts_read(value)) << index)
        })
}

/// Install the key as an interned JVM constant. JDK singletonList must still
/// create a new list for each public getKeyNames call.
pub fn getKeyNames() -> &'static str {
    "MQ0"
}

/// The public formattedValue(long) uses this format with the original
/// String.format, including the active JDK FORMAT locale.
pub fn formattedValuePattern() -> &'static str {
    "%d"
}
