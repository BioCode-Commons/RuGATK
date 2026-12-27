#![allow(non_snake_case)]
pub(crate) fn findNumberOfRepetitions(unit: &[u8], bases: &[u8], leading: bool) -> i32 {
    if !leading {
        return bases
            .rchunks_exact(unit.len())
            .take_while(|chunk| *chunk == unit)
            .count() as i32;
    }
    bases
        .chunks_exact(unit.len())
        .take_while(|chunk| *chunk == unit)
        .count() as i32
}

pub fn findRepeatedSubstring(bases: &[u8]) -> usize {
    for length in 1..=bases.len() {
        let prefix = &bases[..length];
        // Arrays.copyOfRange pads a short final piece with zero bytes.
        if bases[length..]
            .chunks(length)
            .all(|piece| prefix.starts_with(piece) && prefix[piece.len()..].iter().all(|&b| b == 0))
        {
            return length;
        }
    }
    bases.len() + 1
}

pub fn getNumTandemRepeatUnitsForBases(
    reference: &[u8],
    alternate: &[u8],
    remaining: &[u8],
) -> ([i32; 2], Vec<u8>) {
    let longer = if alternate.len() > reference.len() {
        alternate
    } else {
        reference
    };
    let size = findRepeatedSubstring(longer);
    let unit = if longer.is_empty() {
        vec![0]
    } else {
        longer[..size].to_vec()
    };
    let existing = findNumberOfRepetitions(&unit, reference, true);
    let counts = [reference, alternate].map(|a| {
        findNumberOfRepetitions(&unit, &[a, remaining].concat(), true).wrapping_sub(existing)
    });
    (counts, unit)
}

#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
pub(crate) fn getNumTandemRepeatUnits(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    remaining: &[u8],
) -> crate::failure::HtsResult<Option<(Vec<i32>, Vec<u8>)>> {
    let reference = vc.getReference();
    let alts = vc.getAlternateAlleles();
    if alts.iter().all(|a| a.length() == reference.length()) {
        return Ok(None);
    }
    let withoutPad = |bases: &[u8]| {
        if bases.is_empty() {
            Err(crate::failure::Failure(
                3,
                "java.lang.IllegalArgumentException: 1 > 0".into(),
            ))
        } else {
            Ok(())
        }
    };
    let reference = reference.getBases();
    withoutPad(reference)?;
    let mut lengths = Vec::with_capacity(alts.len() + 1);
    let mut unit = Vec::new();
    for alt in alts {
        let alternate = alt.getBases();
        withoutPad(alternate)?;
        let ([r, a], current) =
            getNumTandemRepeatUnitsForBases(&reference[1..], &alternate[1..], remaining);
        if r == 0 || a == 0 {
            return Ok(None);
        }
        if lengths.is_empty() {
            lengths.push(r);
        }
        lengths.push(a);
        unit = current;
    }
    Ok(Some((lengths, unit)))
}
