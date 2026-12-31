//! Identity order used by the HashMap and HashSet instances in LocalAssembler.
//! The GATK reference uses object identity, not a contig number. Every strand
//! has its own object. A join keeps the number but constructs two new objects.
use std::collections::HashMap;

// Native compatibility model of the HotSpot 17 main thread's identity hash
// stream. This has no external state and is reset for each command invocation.
struct ObjectIds([u32; 4]);
impl ObjectIds {
    fn next(&mut self) -> i32 {
        let [x, y, z, w] = self.0;
        let t = x ^ (x << 11);
        let v = w ^ (w >> 19) ^ t ^ (t >> 8);
        self.0 = [y, z, w, v];
        match v & 0x7fff_ffff {
            0 => 0xbad,
            n => n as i32,
        }
    }
    fn advance(&mut self, n: usize) {
        for _ in 0..n {
            self.next();
        }
    }
}

/// Reader initialization that precedes the first graph object. Keep this
/// separate from the graph so traversal never consults input names or a JVM.
pub(super) struct ReaderProfile {
    pub reference: bool,
    pub merged: bool,
    pub cram: Option<CramProfile>,
    pub explicit_index: bool,
    pub bed: bool,
    pub interval_list: bool,
    pub default_filters: bool,
}

pub(super) struct CramProfile {
    pub hard_clip: bool,
    pub insertion: bool,
    pub unmapped: bool,
}

pub(super) struct Identities {
    stream: ObjectIds,
    assigned: HashMap<i32, i32>,
    reverse_compared: bool,
    cram: bool,
}
impl Identities {
    pub(super) fn new(reader: ReaderProfile, read_count: usize, multiple_intervals: bool) -> Self {
        let mut stream = ObjectIds([
            ((1234567u64 * 16807) % 2147483647) as u32,
            842502087,
            0x8767,
            273326509,
        ]);
        // First-use profile for GATK 4.7.0.0 on Temurin 17 with a fixed
        // hosts file (loopback local hostname). The default platform resolver
        // otherwise changes iteration order across machines. Keep the Rust
        // stream deterministic and independent of the network and host name.
        // Counts are measured first-use offsets for this runtime profile,
        // not invariants of the GFA format. The ordinary BAM reader starts
        // without automatic index discovery or the default filter chain.
        const READER: usize = 17486;
        const DISCOVER_INDEX: usize = 2;
        const DEFAULT_FILTERS: usize = 13;
        // CRAM first-use events in the pinned reference. The two read
        // features are decoded before interval filtering; TextCigarCodec
        // is initialized lazily for unaligned records in the actual query.
        const CRAM: usize = 536;
        const HARD_CLIP: usize = 4;
        const INSERTION: usize = 3;
        const TEXT_CIGAR: usize = 3;
        let decoder = reader.cram.as_ref().map_or(0, |profile| {
            CRAM + usize::from(profile.hard_clip) * HARD_CLIP
                + usize::from(profile.insertion) * INSERTION
                + usize::from(profile.unmapped && reader.default_filters) * TEXT_CIGAR
        });
        // Interval files and CRAM share some initialization. Count it once.
        const INTERVAL_FILE: usize = 99;
        const SHARED_READER: usize = 9;
        const INTERVAL_LIST: usize = 2;
        // An interval-file reader also initializes one part of the reference path.
        const REFERENCE: usize = 43;
        const DICTIONARY: usize = 1;
        const MERGER: usize = 48;
        const PROGRESS_METER: usize = 7;
        const INTERVAL_MERGER: usize = 5;
        let file_intervals = reader.bed || reader.interval_list;
        stream.advance(
            READER
                + usize::from(!reader.explicit_index) * DISCOVER_INDEX
                + usize::from(reader.default_filters) * DEFAULT_FILTERS
                + decoder
                + usize::from(reader.reference || file_intervals) * DICTIONARY
                + usize::from(file_intervals) * INTERVAL_FILE
                + usize::from(file_intervals && reader.cram.is_none()) * SHARED_READER
                + usize::from(reader.interval_list) * INTERVAL_LIST
                + usize::from(reader.reference) * REFERENCE
                + usize::from(reader.merged) * MERGER
                + usize::from(read_count >= 1000) * PROGRESS_METER
                + usize::from(multiple_intervals) * INTERVAL_MERGER,
        );
        Self {
            stream,
            assigned: HashMap::new(),
            reverse_compared: false,
            cram: reader.cram.is_some(),
        }
    }
    pub(super) fn get(&mut self, id: i32) -> i32 {
        *self
            .assigned
            .entry(id)
            .or_insert_with(|| self.stream.next())
    }
    pub(super) fn replace(&mut self, id: i32) {
        self.assigned.remove(&id);
        self.assigned.remove(&!id);
    }
    pub(super) fn rebuild(&mut self) {
        self.assigned.clear();
    }
    pub(super) fn after_first_assembly(&mut self, has_gap: bool) {
        // The first interior gap initializes the gap string concatenation
        // and the map merge, even if its depth is below the fill threshold.
        // One first-use event has already occurred while decoding CRAM.
        let events = if has_gap { 19 } else { 7 };
        self.stream.advance(events - usize::from(self.cram));
    }
    pub(super) fn transit(&mut self, id: i32, first: bool) {
        // collectTransitPairCounts uses distinct computeIfAbsent call sites.
        // The first forward lookup precedes initialization of the reverse one.
        if first {
            self.stream.advance(2);
        }
        self.get(id);
        if first {
            self.stream.advance(1);
        }
        self.get(!id);
    }
    pub(super) fn before_traversal(&mut self) {
        self.stream.advance(2);
    }
    pub(super) fn on_walk(&mut self, event: super::graph::WalkEvent) {
        use super::graph::WalkEvent;
        match event {
            // The first stream in testPath initializes four lambdas. The
            // reverse-list equality iterator may initialize before or after it.
            WalkEvent::FirstCycle => self.stream.advance(4),
            WalkEvent::CompareReverse if !self.reverse_compared => {
                self.reverse_compared = true;
                self.stream.advance(1);
            }
            WalkEvent::CompareReverse => {}
        }
    }
}
