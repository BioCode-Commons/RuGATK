//! Allele-biased removal of contamination and per-sample input fractions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    math_utils_native::sampleIndicesWithoutReplacement,
    standard_caller_argument_collection_native::SampleContamination,
    variant_walker_base_native::internal,
    x_read_lines_native::XReadLines,
};
use commons_math::random::Well19937c;
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::{
    io::file as javaFile,
    lang::{double, j_str::JStr},
    util::hash_map::HashMap,
};
use std::{collections::HashSet, path::Path};

/// Only the two largest bins and the sum enter the score. A single
/// pass over the counts avoids sorting a copy for each candidate pair.
fn scoreAlleleCounts(alleleCounts: &[i32]) -> i32 {
    if alleleCounts.len() < 2 { return 0; }
    let mut maxCount = i32::MIN;
    let mut nextBestCount = i32::MIN;
    let mut total = 0_i64;
    for &n in alleleCounts {
        total += i64::from(n);
        if n >= maxCount {
            nextBestCount = maxCount;
            maxCount = n;
        } else if n > nextBestCount {
            nextBestCount = n;
        }
    }
    let remainderCount = (total as i32).wrapping_sub(maxCount).wrapping_sub(nextBestCount);
    maxCount.wrapping_sub(nextBestCount).wrapping_add(remainderCount)
        .min(nextBestCount.wrapping_add(remainderCount).wrapping_abs())
}

/// Java tries pairs in allele order and only replaces the first minimum
/// on a strict improvement. Borrow the same scratch bins for every pair.
fn targetAlleleCounts(mut alleleCounts: Vec<i32>, numReadsToRemove: i32) -> Vec<i32> {
    let mut maxScore = scoreAlleleCounts(&alleleCounts);
    let numReadsToRemovePerAllele = numReadsToRemove / 2;
    let mut best = None;
    for i in 0..alleleCounts.len() {
        let originalI = alleleCounts[i];
        for j in i..alleleCounts.len() {
            let originalJ = alleleCounts[j];
            if i == j {
                alleleCounts[i] = originalI.wrapping_sub(numReadsToRemove).max(0);
            } else {
                alleleCounts[i] = originalI.wrapping_sub(numReadsToRemovePerAllele).max(0);
                alleleCounts[j] = originalJ.wrapping_sub(numReadsToRemovePerAllele).max(0);
            }
            let score = scoreAlleleCounts(&alleleCounts);
            if score < maxScore {
                maxScore = score;
                best = Some((i, alleleCounts[i], j, alleleCounts[j]));
            }
            alleleCounts[i] = originalI;
            alleleCounts[j] = originalJ;
        }
    }
    if let Some((i, remainingI, j, remainingJ)) = best {
        alleleCounts[i] = remainingI;
        alleleCounts[j] = remainingJ;
    }
    alleleCounts
}

/// The parallel slices represent evidenceByBestAlleleMap in LinkedHashMap
/// order. Return the original evidence columns, leaving read equality and
/// the final index ordering to AlleleLikelihoods.removeEvidence.
pub(crate) fn selectAlleleBiasedEvidence(
    alleles: &[Allele],
    groups: &[Vec<usize>],
    contaminationFraction: f64,
    random: &mut Well19937c,
) -> HtsResult<Vec<usize>> {
    if alleles.len() != groups.len() {
        return Err(Failure(3, "Inconsistent allele and evidence group counts".into()));
    }
    let totalEvidence = groups.iter().fold(0i32, |n, g| n.wrapping_add(g.len() as i32));
    let numEvidenceToRemove = (f64::from(totalEvidence) * contaminationFraction) as i32;
    if numEvidenceToRemove == 0 { return Ok(Vec::new()); }

    // NO_CALL counts towards the total, but not towards either score.
    let noCall = alleles.iter().position(|a| a == &Allele::NO_CALL);
    let included = groups.iter().enumerate()
        .filter_map(|(i, group)| (Some(i) != noCall).then_some(group.as_slice()));
    let counts = included.clone().map(|group| group.len() as i32).collect();
    let targets = targetAlleleCounts(counts, numEvidenceToRemove);
    let mut removed = Vec::new();
    for (group, target) in included.zip(targets) {
        if (group.len() as i32) > target {
            downsampleElements(group, group.len() as i32 - target, random, &mut removed)?;
        }
    }
    Ok(removed)
}

fn downsampleElements(
    evidence: &[usize],
    numElementsToRemove: i32,
    random: &mut Well19937c,
    removed: &mut Vec<usize>,
) -> HtsResult<()> {
    if numElementsToRemove == 0 { return Ok(()); }
    if numElementsToRemove >= evidence.len() as i32 {
        removed.extend_from_slice(evidence);
    } else {
        // Only a partial removal advances Utils.getRandomDataGenerator.
        let indices = sampleIndicesWithoutReplacement(random, evidence.len() as i32, numElementsToRemove)?;
        removed.extend(indices.into_iter().map(|i| evidence[i as usize]));
    }
    Ok(())
}

fn malformed(detail: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {detail}"))
}

pub fn loadContaminationFile(
    file: &Path,
    defaultContaminationFraction: f64,
    sampleIDs: Option<&[&str]>,
    mut info: impl FnMut(&str),
) -> HtsResult<SampleContamination> {
    let mut entries: HashMap<String, f64> = HashMap::new();
    let mut nonSamples = Vec::new();
    let mut ignored = HashSet::new();
    let selected = sampleIDs.map(|ids| ids.iter().copied().collect::<HashSet<_>>());
    let reader = XReadLines::new(file, true, None, |e| {
        // File.getAbsolutePath retains dot components. Only the outer
        // path is made absolute; the nested NIO exception uses its input.
        let absolute = javaFile::absolute(file).unwrap_or_else(|_| file.display().to_string());
        Failure(2, format!("I/O Error while reading sample-contamination file {absolute}: {e}"))
    })?;
    for line in reader {
        let line = line?;
        // The reader has applied String.trim and discarded empty lines.
        let mut fields = line.split('\t');
        let (Some(sample), Some(raw), None) = (fields.next(), fields.next(), fields.next()) else {
            return Err(malformed(format!("Contamination file must have exactly two, tab-delimited columns. Offending line:\n{line}")));
        };
        if sample.is_empty() || raw.is_empty() {
            return Err(malformed(format!("Contamination file can not have empty strings in either column. Offending line:\n{line}")));
        }
        let value = double::parseDouble(&JStr::from(raw)).map_err(|_| malformed(format!(
            "Contamination file contains unparsable double in the second field. Offending line: {line}"
        )))?;
        if entries.containsKey(sample).map_err(internal)? {
            return Err(malformed(format!(
                "Contamination file contains duplicate entries for input name {sample}"
            )));
        }
        // Keep Java's two comparisons. A parsed NaN is accepted.
        if value < 0.0 || value > 1.0 {
            return Err(malformed(format!("Contamination file contains unacceptable contamination value (must be 0<=x<=1): {line}")));
        }
        if selected.as_ref().is_none_or(|set| set.contains(sample)) {
            entries.put(sample.to_owned(), value).map_err(internal)?;
        } else if !ignored.contains(sample) {
            let name = std::rc::Rc::<str>::from(sample);
            ignored.insert(std::rc::Rc::clone(&name));
            nonSamples.push(name);
        }
    }
    if !entries.isEmpty().map_err(internal)? {
        let included = entries
            .keySet()
            .map_err(internal)?
            .map(String::as_str)
            .collect::<Vec<_>>();
        info(&format!("The following samples were found in the Contamination file and will be processed at the contamination level therein: [{}]",included.join(", ")));
        if let Some(ids) = sampleIDs {
            let mut missing = Vec::new();
            for &sample in ids {
                if !entries.containsKey(sample).map_err(internal)? {
                    missing.push(sample);
                }
            }
            if !missing.is_empty() {
                info(&format!("The following samples were NOT found in the Contamination file and will be processed at the default contamination level: [{}]",missing.join(", ")));
            }
        }
    }
    if !nonSamples.is_empty() {
        info(&format!("The following entries were found in the Contamination file but were not SAMPLEIDs. They will be ignored: [{}]",nonSamples.join(", ")));
    }
    let mut result = SampleContamination::new(defaultContaminationFraction);
    result.setSampleContamination(entries)?;
    Ok(result)
}
