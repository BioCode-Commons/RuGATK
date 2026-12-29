//! ReadTagValueFilter argument declarations for the GATK read filter descriptor.

pub(crate) mod native {
    use crate::failure::{Failure, HtsResult};
    use ruhtsjdk::htsjdk::samtools::{util::FormatUtil, SAMRecord, SAMTagValue};

    enum Operator {
        Less, LessOrEqual, Greater, GreaterOrEqual, Equal, NotEqual,
    }
    pub(crate) struct ReadTagValueFilter<'a> {
        name: &'a str,
        comparison: f32,
        op: Operator,
    }

    fn parse_float(value: &str) -> Option<f32> {
        // FormatUtil also accepts these two metrics-file placeholders.
        // Float.parseFloat, as used for SAM attributes, rejects both.
        if matches!(value, "?" | "-?") { return None; }
        FormatUtil::new().parseFloat(value).ok()
    }

    impl<'a> ReadTagValueFilter<'a> {
        pub(crate) fn new(name: &'a str, comparison: Option<&str>, op: Option<&str>) -> HtsResult<Self> {
            let (comparison, op) = Self::parse_operands(comparison, op)?;
            Ok(Self { name, comparison, op })
        }

        /// A walker that never evaluates a read still performs Barclay type
        /// conversion. Both the Float and Operator fields can be cleared.
        pub(crate) fn validate_operands(comparison: Option<&str>, op: Option<&str>) -> HtsResult<()> {
            Self::parse_operands(
                comparison.filter(|&s| s != "null"), op.filter(|&s| s != "null"),
            ).map(|_| ())
        }

        fn parse_operands(comparison: Option<&str>, op: Option<&str>) -> HtsResult<(f32, Operator)> {
            let comparison = match comparison {
                None => 0.0,
                Some(raw) => parse_float(raw).ok_or_else(|| Failure(1, format!(
                    "Argument read-filter-tag-comp has a bad value: {raw}. Failure constructing 'Float' from the string '{raw}'."
                )))?,
            };
            let op = match op.unwrap_or("EQUAL") {
                "LESS" => Operator::Less,
                "LESS_OR_EQUAL" => Operator::LessOrEqual,
                "GREATER" => Operator::Greater,
                "GREATER_OR_EQUAL" => Operator::GreaterOrEqual,
                "EQUAL" => Operator::Equal,
                "NOT_EQUAL" => Operator::NotEqual,
                other => return Err(Failure(1, format!(
                    "Argument read-filter-tag-op has a bad value: {other}. '{other}' is not a valid value for Operator. Allowed values are Possible values: {{LESS, LESS_OR_EQUAL, GREATER, GREATER_OR_EQUAL, EQUAL, NOT_EQUAL}} "
                ))),
            };
            Ok((comparison, op))
        }

        pub(crate) fn test(&self, read: &SAMRecord) -> HtsResult<bool> {
            // ReadUtils.assertAttributeNameIsLegal runs when a record reaches
            // this predicate. Arbitrary Unicode tags require JDK Character.
            if !self.name.is_ascii() {
                return Err(Failure(69, "Non-ASCII SAM attribute names are unsupported".into()));
            }
            if !matches!(self.name.as_bytes(), [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric()) {
                return Err(Failure(3, format!("java.lang.IllegalArgumentException: Read attribute {} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/", self.name)));
            }
            let Some(value) = read.getAttribute(self.name).map_err(|e| Failure(3, e.to_string()))? else {
                return Ok(false);
            };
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
            let y = self.comparison;
            // Float.equals distinguishes signed zeros and canonicalizes NaNs.
            let equal = || x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan());
            Ok(match self.op {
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
