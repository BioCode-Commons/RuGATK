//! CountingReadFilter.fromList builds a left-associated AND tree of delegates.
use crate::java_stack_trace::Site;
const COUNT: &str = "org.broadinstitute.hellbender.engine.filters.CountingReadFilter";
const AND: &str = "org.broadinstitute.hellbender.engine.filters.CountingReadFilter$CountingAndReadFilter";

pub(crate) fn typed_test_callers(index: usize, n: usize, invert: bool) -> Vec<Site> {
    let mut counting = Vec::new();
    if invert {
        counting.push(Site::new(
            "org.broadinstitute.hellbender.engine.filters.ReadFilter$ReadFilterNegate",
            "test",
            "ReadFilter.java",
            46,
        ))
    }
    counting.push(Site::new(COUNT, "test", "CountingReadFilter.java", 122));
    // The descriptor forms a left-associated AND tree. Each outer node above
    // the currently executing delegate contributes exactly one typed test frame.
    for _ in 0..n - index.max(1) {
        counting.push(Site::new(AND, "test", "CountingReadFilter.java", 212));
    }
    counting
}

pub(crate) fn test_callers(index: usize, n: usize, invert: bool) -> Vec<Site> {
    let mut counting = typed_test_callers(index, n, invert);
    let bridge = if n == 1 { (COUNT, 26) } else { (AND, 200) };
    counting.push(Site::new(
        bridge.0,
        "test",
        "CountingReadFilter.java",
        bridge.1,
    ));
    counting
}
