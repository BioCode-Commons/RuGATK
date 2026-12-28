//! ReadTagValueFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use crate::failure::{Failure, HtsResult};
    use ruhtsjdk::htsjdk::samtools::{util::FormatUtil, SAMRecord, SAMTag, SAMTagValue};

    #[derive(Clone, Copy)]
    enum Operator {
        Less, LessOrEqual, Greater, GreaterOrEqual, Equal, NotEqual,
    }
    pub(crate) struct ReadTagValueFilter<'a> {
        name: &'a str,
        binary_tag: Option<i16>,
        comparison: Option<f32>,
        op: Option<Operator>,
    }

    fn parse_float(value: &str) -> Option<f32> {
        // FormatUtil also accepts these two metrics-file placeholders.
        // Float.parseFloat, as used for SAM attributes, rejects both.
        if matches!(value, "?" | "-?") { return None; }
        FormatUtil::new().parseFloat(value).ok()
    }

    // These values are bound by Barclay before filter selection. The
    // unboxed tag and comparison are immutable across worker instances.
    #[derive(Clone, Copy)]
    pub(crate) struct Arguments {
        binary_tag: Option<i16>,
        comparison: Option<f32>,
        op: Option<Operator>,
    }

    impl Default for Arguments {
        fn default() -> Self {
            Self { binary_tag: None, comparison: Some(0.0), op: Some(Operator::Equal) }
        }
    }

    impl Arguments {
        pub(crate) fn set_comparison(&mut self, raw: &str) -> HtsResult<()> {
            self.comparison = match raw {
                "null" => None,
                _ => Some(parse_float(raw).ok_or_else(|| Failure(1, format!(
                    "Argument read-filter-tag-comp has a bad value: {raw}. Failure constructing 'Float' from the string '{raw}'."
                )))?),
            };
            Ok(())
        }

        pub(crate) fn set_operator(&mut self, raw: &str) -> HtsResult<()> {
            self.op = match raw {
                "null" => None,
                "LESS" => Some(Operator::Less),
                "LESS_OR_EQUAL" => Some(Operator::LessOrEqual),
                "GREATER" => Some(Operator::Greater),
                "GREATER_OR_EQUAL" => Some(Operator::GreaterOrEqual),
                "EQUAL" => Some(Operator::Equal),
                "NOT_EQUAL" => Some(Operator::NotEqual),
                other => return Err(Failure(1, format!(
                    "Argument read-filter-tag-op has a bad value: {other}. '{other}' is not a valid value for Operator. Allowed values are Possible values: {{LESS, LESS_OR_EQUAL, GREATER, GREATER_OR_EQUAL, EQUAL, NOT_EQUAL}} "
                ))),
            };
            Ok(())
        }

        pub(crate) fn set_name(&mut self, name: &str) {
            // Compute the SAM key once, but only fail if the read reaches
            // this predicate. A preceding filter may reject every read.
            self.binary_tag = match name.as_bytes() {
                [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric() => {
                    SAMTag::makeBinaryTag(name).ok()
                }
                _ => None,
            };
        }

        pub(crate) fn filter<'a>(self, name: &'a str) -> ReadTagValueFilter<'a> {
            ReadTagValueFilter {
                name,
                binary_tag: self.binary_tag,
                comparison: self.comparison,
                op: self.op,
            }
        }
    }

    impl<'a> ReadTagValueFilter<'a> {
        pub(crate) fn new(name: &'a str, comparison: Option<&str>, op: Option<&str>) -> HtsResult<Self> {
            let mut values = Arguments::default();
            if let Some(raw) = comparison { values.set_comparison(raw)?; }
            if let Some(raw) = op { values.set_operator(raw)?; }
            values.set_name(name);
            Ok(values.filter(name))
        }

        pub(crate) fn test(&self, read: &SAMRecord) -> HtsResult<bool> {
            let Some(tag) = self.binary_tag else {
                if !self.name.is_ascii() {
                    return Err(Failure(69, "Non-ASCII SAM attribute names are unsupported".into()));
                }
                return Err(Failure(3, format!("java.lang.IllegalArgumentException: Read attribute {} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/", self.name)));
            };
            let Some(value) = read.getAttribute(tag).map_err(|e| Failure(3, e.to_string()))? else {
                return Ok(false);
            };
            // Java evaluates hasAttribute before the boxed comparison and
            // dereferences the operator before converting a present tag.
            let Some(y) = self.comparison else { return Ok(false); };
            let op = self.op.as_ref().ok_or_else(|| Failure(3,
                "java.lang.NullPointerException: Cannot read field \"comp\" because \"this.readFilterTagOp\" is null".into(),
            ))?;
            let x = match value {
                SAMTagValue::Float(x) => Some(*x),
                SAMTagValue::String(s) => parse_float(s),
                SAMTagValue::Character(c) if (48..=57).contains(c) => Some(f32::from(*c - 48)),
                // Direct integer rounding agrees with parsing its exact
                // decimal expansion as a Java float.
                other => other.asInteger().map(|v| v as f32),
            }.ok_or_else(|| Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: Attribute {} not of (or convertible to) type integer", self.name
            )))?;
            // Float.equals distinguishes signed zeros and canonicalizes NaNs.
            let equal = || x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan());
            Ok(match op {
                Operator::Less => x < y,
                Operator::LessOrEqual => x <= y,
                Operator::Greater => x > y,
                Operator::GreaterOrEqual => x >= y,
                Operator::Equal => equal(),
                Operator::NotEqual => !equal(),
            })
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readFilterTagName: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-tag",
        short: "",
        kind: "String",
        doc: "Look for this tag in read",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadTagValueFilter"),
                member: "readFilterTagName",
                default_value: "null",
                collection: false,
                primitive: false,
                optional: false,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readFilterTagComp: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-tag-comp",
        short: "",
        kind: "Float",
        doc: "Compare value in tag to this value",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadTagValueFilter"),
                member: "readFilterTagComp",
                default_value: "0.0",
                collection: false,
                primitive: false,
                optional: true,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readFilterTagOp: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "read-filter-tag-op", short: "", kind: "Operator",
    doc: "Compare value in tag to value with this operator. If T is the value in the tag, OP is the operation provided, and V is the value in read-filter-tag, then the read will pass the filter iff T OP V is true.",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("ReadTagValueFilter"),
        member: "readFilterTagOp", default_value: "EQUAL", collection: false,
        primitive: false, optional: true, expand: false, advanced: false,
        mutex: &[], allowed: &["LESS", "LESS_OR_EQUAL", "GREATER", "GREATER_OR_EQUAL", "EQUAL", "NOT_EQUAL"],
    }),
};

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    tag: Option<&str>,
    expected: f32,
    op: &str,
) -> crate::reference_types::HtsResult<bool> {
    use crate::java_stack_trace::{AtJavaSite, Site};
    let site = Site::new(
        "org.broadinstitute.hellbender.engine.filters.ReadTagValueFilter",
        "test",
        "ReadTagValueFilter.java",
        73,
    );
    if !read.hasAttribute(tag).at_pending(read.env, site)? {
        return Ok(false);
    }
    let actual = read
        .getAttributeAsFloat(tag)
        .at_pending(
            read.env,
            Site::new(
                "org.broadinstitute.hellbender.engine.filters.ReadTagValueFilter",
                "test",
                "ReadTagValueFilter.java",
                75,
            ),
        )?
        .expect("hasAttribute checked the same SAMRecord");
    let equal = actual.to_bits() == expected.to_bits() || actual.is_nan() && expected.is_nan();
    Ok(match op {
        "LESS" => actual < expected,
        "LESS_OR_EQUAL" => actual <= expected,
        "GREATER" => actual > expected,
        "GREATER_OR_EQUAL" => actual >= expected,
        "NOT_EQUAL" => !equal,
        "EQUAL" => equal,
        _ => unreachable!("validated operator"),
    })
}
