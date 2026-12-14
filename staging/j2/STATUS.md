# J2 status (clean-room java.util collections order + java.util.Random)

Standalone staging crate, std only, never pushed. Sources mirror the future
`src/main/rust/java/` layout: `src/java/lang/{Object,StrictMath}.rs`,
`src/java/util/{HashMap,HashSet,LinkedHashMap,LinkedHashSet,TreeMap,Random,Collections}.rs`.
Implemented from Javadoc/JLS and black-box probes only (no OpenJDK source read).

## Done
- `JavaHash`/`JavaEq` (Object.rs) for i8..i64, u16, f32, f64, bool, char, str/String, [u16] (UTF-16
  String.hashCode), refs/Box/Rc/Arc/Option; `WithHash<T>` for GATK classes with a user i32 hash.
- HashMap/HashSet model (order, resize, capacity), LinkedHashMap (insertion/access order,
  removeEldestEntry), LinkedHashSet, TreeMap (BTreeMap + comparator types, navigation).
- Treeify detection -> `needsJvmFallback()` + `OpLog` (byte format on `OpLog` in HashMap.rs;
  reference replayer tests/java/driver/OpLogReplayer.java).
- Random: setSeed, next, nextInt, nextInt(bound), nextInt(origin,bound), nextLong, nextBoolean,
  nextFloat, nextDouble, nextBytes, nextGaussian (cached value), ints/doubles streams;
  Collections.shuffle(list, rnd); StrictMath.log (fdlibm) and sqrt.
- Model docs: docs/HashMap-model.md (rules R1-R19 + verification results), docs/Random-model.md
  (rule sources + GATK RNG usage survey). Probe evidence: docs/evidence/.

## Inferred HashMap model (summary; precise rules in docs/HashMap-model.md)
- bucket = (h ^ (h >>> 16)) & (n-1); iterate buckets 0..n-1, each bucket in list order.
- put-style inserts append at the bucket tail; computeIfAbsent/compute/merge insert at the head.
- Resize doubles n and splits each bucket preserving relative order (lo stays, hi moves to +n).
- put: insert, then if the bucket already had >= 8 entries: treeify (resize instead if n < 64);
  then ++size > threshold -> resize. compute family: resize first if size > threshold or no
  table (even when nothing is inserted), treeify at >= 7 existing, no post-insert check.
- Threshold: (int)(n*lf) at allocation; on resize with n >= 16 threshold doubles (int arithmetic,
  can wrap); allocation from requested capacity uses tableSizeFor(c) (power of two, 0 -> 1,
  max 2^30). No requested capacity -> 16/12 regardless of lf.
- putAll / copy ctor: empty table -> presize tableSizeFor((int)(s/lf + 1.0f)) if above threshold;
  allocated table -> resize WHILE s > threshold; then put in source iteration order. clone keeps
  lf and allocates lazily. HashSet(Collection) = HashSet(max((int)(size/.75f)+1, 16)) + adds.
- Never shrinks; clear keeps capacity; get/remove/replace/computeIfPresent never resize/allocate.

## Treeify flag
Raised when a bin would become a tree (>= 8 existing in a put, >= 7 in compute-style, at n >= 64);
sticky until clear(); propagated by copy ctor/putAll/clone. Tree-bin order is not modelled: on the
flag, replay the op log on a real java.util.HashMap (plan v2 fallback). Iterator removal is
logged separately (0x17) because it differs from remove(key) in tree bins.

## Verified (all against Temurin 17)
- HashMap gate: sequences 0..10^6, lengths 1..10^4: 1,082,573,126 ops, 876,456,932 checkpoints,
  0 unflagged mismatches, 0 size mismatches, 0/599,048 capacity mismatches; 106,235 flagged
  sequences (45,015,577 treeify events), 87% of flagged checkpoints differed in the model (flag is
  necessary); 650,025 op-log replays with 0 differences. docs/results/hashmap_diff_1e6.txt.
- Extra: seqs 10^6..1.1x10^6 (109M ops) and 2x10^6..+2000 with lengths up to 10^5: 0 unflagged
  mismatches, 0 replay differences; ~94% of flagged sequences actually diverged.
- Random: 20,000 seeds x 1,000 = 2x10^7 outputs per method (next, nextInt, nextInt(bound),
  nextInt(origin,bound), nextLong, nextDouble, nextFloat, nextBoolean, nextBytes, nextGaussian,
  ints/doubles streams), shuffle of 20,000 lists of sizes 0..10^4, StrictMath.log 2x10^8 outputs:
  all bit-identical. docs/results/random_diff_full.txt.
- tests/unit.rs: 10 offline tests with JVM-observed values.

## Not verified / untested
- Sequences longer than 10^5 ops and maps above 16,384 keys: the 10^6-op/large-pool run was
  stopped at wrap-up. A first attempt reached 914 of 1000 sequences (64M ops, 0 failing) before
  it was stopped to change collision caps; the rerun's numbers were not captured. No complete
  result exists.
- Tree-bin order (by design: fallback). Stand-in keys for GATK classes in tree bins need the real
  class's compareTo/identity hash at replay.
- Not implemented: nextLong(bound), nextDouble(bound), nextGaussian(mean,sd), nextExponential
  (unused by GATK); null values; Set.of/Map.of order (varies per JVM run, a hazard).
- StrictMath.log is an fdlibm port in Rust: this goes against PORTING.md's "no Rust transcendentals"
  rule but it is StrictMath-specified and verified bit-exact; needs a lead decision. Negative input
  returns 0xfff8000000000000 (x86-64 JVM NaN).

## Harness fixes in the last session
- Pipe deadlock for sequences with more than ~8k checkpoints (request now written from a separate
  thread). Large pools (65536..1048576 keys) are used only when J2_MAXLEN > 10000, with collision
  families capped at ~1024 keys per hash so the list-bucket model stays tractable.

## Next steps
1. Rerun the long/large batch to completion (command below) and record it.
2. J1: implement JavaHash/JavaEq/JavaKeyEncode for JStr.
3. Move sources into rugatk-core src/main/rust/java/ when P0.2 lands.

## Commands
    source ~/opt/rugatk-env.sh
    cargo test --release --test unit
    J2_SEQS=1000000 J2_WORKERS=64 cargo test --release --test hashmap_diff        # gate (~10 min on 64 cores)
    J2_SEQS=1000 J2_START=3000000 J2_WORKERS=48 J2_MAXLEN=1000000 cargo test --release --test hashmap_diff
    J2_RSEEDS=20000 J2_RPER=1000 J2_RWORKERS=40 cargo test --release --test random_diff
    # probes: javac --release 17 -d tests/java/build tests/java/probe/*.java; java -cp tests/java/build Probe
