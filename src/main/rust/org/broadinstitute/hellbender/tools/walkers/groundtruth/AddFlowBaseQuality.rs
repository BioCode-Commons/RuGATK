//! GATK AddFlowBaseQuality on authentic tp/t0 reads.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    flow_based_argument_collection_native::{doubleArg, integerArg, FlowBasedArgumentCollection},
    flow_based_read_native::FlowBasedRead,
    flow_based_read_utils_native::{calcFlowOrderLength, getReadGroupInfo, ReadGroupInfo},
    gatk_read_writer::GATKReadWriter,
    qual_quantizer::log10,
    queryname_sam::exception,
    read_walker_native::sam::{run_sam, SAMWriterReadWalker},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsString, process::ExitCode};

pub(crate) struct AddFlowBaseQuality {
    fbargs: FlowBasedArgumentCollection,
    minErrorRate: f64,
    maxQualityScore: i32,
    replaceQualityMode: bool,
    groups: HashMap<String, ReadGroupInfo>,
    fbRead: FlowBasedRead,
}
impl AddFlowBaseQuality {
    fn addBaseQuality(&mut self, mut read: SAMRecord) -> HtsResult<SAMRecord> {
        let info = getReadGroupInfo(
            &mut self.groups,
            &read,
            self.fbargs.flowMatrixMods.as_deref(),
        )?;
        let n = read.getReadBases().unwrap_or_default().len();
        self.fbRead
            .readFlowMatrix(&read, info, &self.fbargs, self.minErrorRate)?;
        let len = calcFlowOrderLength(&info.flowOrder);
        let probs = generateBaseErrorProbability(&self.fbRead, n, len)?;
        let phred = convertErrorProbToPhred(&probs, self.maxQualityScore);
        if self.replaceQualityMode {
            let old = convertPhredToString(read.getBaseQualities().unwrap_or_default());
            read.setAttribute("OQ", Some(SAMTagValue::String(old)))
                .map_err(|e| exception(e.className(), e))?;
            read.setBaseQualities(phred);
        } else {
            read.setAttribute(
                "XQ",
                Some(SAMTagValue::String(convertPhredToString(&phred))),
            )
            .map_err(|e| exception(e.className(), e))?;
        }
        Ok(read)
    }
}
fn convertErrorProbToPhred(error: &[f64], max: i32) -> Vec<u8> {
    error
        .iter()
        .map(|&p| {
            if p == 0.0 {
                max as u8
            } else {
                max.min((-10.0 * log10(p)) as i32) as u8
            }
        })
        .collect()
}
fn convertPhredToString(phred: &[u8]) -> String {
    let mut bytes = Vec::with_capacity(phred.len());
    bytes.extend(phred.iter().map(|b| b.wrapping_add(b'!')));
    String::from_utf8(bytes).unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned())
}
fn generateBaseErrorProbability(fb: &FlowBasedRead, n: usize, cycle: usize) -> HtsResult<Vec<f64>> {
    let mut result = vec![0.0; n];
    let mut base = 0;
    for (flow, &k) in fb.key.iter().enumerate() {
        if k == 0 {
            continue;
        }
        let [first, last] = generateHmerBaseErrorProbabilities(fb, flow, cycle)?;
        result[base] = if base == 0 { fb.bands[flow][1] } else { first };
        base += k as usize;
        if k > 1 {
            result[base - 1] = last
        }
        if base == n {
            result[n - 1] = fb.bands[flow][1]
        }
    }
    Ok(result)
}
fn generateHmerBaseErrorProbabilities(
    fb: &FlowBasedRead,
    flow: usize,
    cycle: usize,
) -> HtsResult<[f64; 2]> {
    let first = generateSidedHmerBaseErrorProbability(fb, flow, -1, cycle)?;
    let last = if fb.key[flow] != 1 {
        generateSidedHmerBaseErrorProbability(fb, flow, 1, cycle)?
    } else {
        0.0
    };
    Ok([first, last])
}
fn generateSidedHmerBaseErrorProbability(
    fb: &FlowBasedRead,
    flow: usize,
    side: isize,
    cycle: usize,
) -> HtsResult<f64> {
    let start = flow.saturating_sub(cycle - 1);
    let end = (flow + cycle).min(fb.key.len());
    let keyP = sliceProb(fb, start, end, None);
    let mut sumP = keyP;
    let dirs = [side, -side];
    let n = if fb.key[flow] == 1 { 2 } else { 1 };
    for &step in &dirs[..n] {
        let mut i = flow as isize + step;
        while i >= 0 && (i as usize) < fb.key.len() {
            let dest = i as usize;
            if dest < start || dest >= end {
                return Err(exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "Index {} out of bounds for length {}",
                        i - start as isize,
                        end - start
                    ),
                ));
            }
            if sliceIsValid(&fb.key[start..end], flow - start, dest - start, cycle) {
                sumP += sliceProb(fb, start, end, Some((flow, dest)));
            }
            if fb.key[dest] != 0 {
                break;
            }
            i += step;
        }
    }
    Ok(1.0 - keyP / sumP)
}
// Evaluate the two adjusted entries in place. Keep both the slice product
// and the additions in Java's order, including zero-valued bands.
pub(crate) fn sliceProb(
    fb: &FlowBasedRead,
    start: usize,
    end: usize,
    alternate: Option<(usize, usize)>,
) -> f64 {
    let mut p = 1.0;
    for i in start..end {
        let band = match alternate {
            Some((src, _)) if src == i => 0,
            Some((_, dst)) if dst == i => 2,
            _ => 1,
        };
        p *= fb.bands[i][band];
    }
    p
}
pub(crate) fn sliceIsValid(slice: &[i32], src: usize, dst: usize, cycle: usize) -> bool {
    let mut zeros = 0;
    for (i, &k) in slice.iter().enumerate() {
        if k + i32::from(i == dst) - i32::from(i == src) != 0 {
            zeros = 0
        } else {
            zeros += 1;
            if zeros >= cycle - 1 {
                return false;
            }
        }
    }
    true
}

impl SAMWriterReadWalker for AddFlowBaseQuality {
    const TOOL: &'static str = "AddFlowBaseQuality";
    const EXTRA_ARGS: &'static [Spec<'static>] = &[
        Spec::new("minimal-error-rate", "", false, false),
        Spec::new("maximal-quality-score", "", false, false),
        Spec::new("replace-quality-mode", "", true, false),
    ];
    fn run_os(args: &[OsString]) -> ExitCode {
        let mut specs = Self::EXTRA_ARGS.to_vec();
        specs.extend(
            FlowBasedArgumentCollection::ARGUMENTS
                .iter()
                .map(|(s, _)| *s),
        );
        run_sam(args, false, &specs, Self::execute)
    }
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            minErrorRate: doubleArg(args, "minimal-error-rate", 1e-3)?,
            maxQualityScore: integerArg(args, "maximal-quality-score", 93)?,
            replaceQualityMode: args.get("replace-quality-mode") == Some("true"),
            fbargs: FlowBasedArgumentCollection {
                keepBoundaryFlows: true,
                ..FlowBasedArgumentCollection::parse(args)?
            },
            groups: HashMap::new(),
            fbRead: FlowBasedRead::default(),
        })
    }
    fn apply(&mut self, writer: &mut impl GATKReadWriter, read: SAMRecord) -> HtsResult<()> {
        writer.addRead(self.addBaseQuality(read)?)
    }
}
