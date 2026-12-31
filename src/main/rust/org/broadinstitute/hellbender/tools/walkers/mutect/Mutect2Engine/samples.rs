//! Resolve Mutect2 normal sample names once, before traversal.
use super::{HtsResult, M2ArgumentCollection, SAMFileHeader};
use crate::{
    failure::Failure,
    haplotype_caller_engine_native::{self as hc, SampleSelection},
    io_utils::urlDecode,
};

fn decodeSampleNameIfNecessary(name: &str, samples: &[&str]) -> HtsResult<String> {
    if samples.contains(&name) {
        Ok(name.to_owned())
    } else {
        urlDecode(name)
    }
}

fn checkSampleInBamHeader(name: &str, samples: &[&str]) -> HtsResult<()> {
    if !samples.contains(&name) {
        return Err(Failure(
            2,
            format!(
                "Bad input: Sample {name} is not in BAM header: [{}]",
                samples.join(", ")
            ),
        ));
    }
    Ok(())
}

/// Callers share the header's Java string ordering. A literal name wins over
/// its form-decoded spelling, even if both are valid sample names.
pub fn initializeSamples<'a>(
    header: &'a SAMFileHeader,
    args: &mut M2ArgumentCollection,
) -> HtsResult<SampleSelection<'a>> {
    let selected = hc::initializeSamples(header, None)?;
    let names = &selected.samplesList;
    let mut normal = Vec::with_capacity(args.normalSamples.len());
    for raw in &args.normalSamples {
        let decoded = decodeSampleNameIfNecessary(raw, names)?;
        checkSampleInBamHeader(&decoded, names)?;
        if !normal.contains(&decoded) {
            normal.push(decoded);
        }
    }
    args.normalSamples = normal;
    Ok(selected)
}

impl M2ArgumentCollection {
    pub fn hasNormal(&self) -> bool {
        !self.normalSamples.is_empty()
    }
    pub fn isNormalSample(&self, name: &str) -> bool {
        self.normalSamples.iter().any(|n| n == name)
    }
    pub fn isTumorSample(&self, name: &str) -> bool {
        !self.isNormalSample(name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
    fn header(names: &[&str]) -> SAMFileHeader {
        let mut header = SAMFileHeader::new();
        for (id, name) in names.iter().enumerate() {
            let mut rg = SAMReadGroupRecord::new(&id.to_string());
            rg.setSample(Some(name));
            header.addReadGroup(rg).unwrap();
        }
        header
    }
    #[test]
    fn exact_header_match_precedes_form_decoding() {
        let h = header(&["N+1", "N 1", "T", "N 1", "bad%"]);
        let mut a = M2ArgumentCollection::default();
        a.normalSamples = vec!["N+1".into(), "bad%".into()];
        let s = initializeSamples(&h, &mut a).unwrap();
        assert_eq!(s.samplesList, ["N 1", "N+1", "T", "bad%"]);
        assert!(a.hasNormal() && a.isNormalSample("N+1") && a.isNormalSample("bad%"));
        assert!(a.isTumorSample("N 1"));
    }
    #[test]
    fn form_escapes_and_normal_aliases() {
        let h = header(&["N 1", "T", "N+2", "Né,3", " N, 4 "]);
        let mut a = M2ArgumentCollection::default();
        a.normalSamples = ["N+1", "N%201", "N%2b2", "N%C3%A9,3", " N, 4+"]
            .map(String::from)
            .into();
        initializeSamples(&h, &mut a).unwrap();
        assert_eq!(a.normalSamples, ["N 1", "N+2", "Né,3", " N, 4 "]);
        assert!(a.isTumorSample("T"));
    }
    #[test]
    fn missing_and_malformed_names_do_not_rebind_valid_samples() {
        let h = header(&["T", "N 1"]);
        let mut a = M2ArgumentCollection::default();
        initializeSamples(&h, &mut a).unwrap();
        assert!(!a.hasNormal());
        for (raw, expected) in [
            ("Q+2", "Sample Q 2 is not in BAM header: [N 1, T]"),
            ("N%", "Incomplete trailing escape"),
            ("%XX", "Illegal hex characters"),
        ] {
            a.normalSamples = vec!["N+1".into(), raw.into()];
            let err = initializeSamples(&h, &mut a).err().unwrap();
            assert!(err.1.contains(expected), "{}", err.1);
            assert_eq!(a.normalSamples, ["N+1", raw]);
        }
    }
}
