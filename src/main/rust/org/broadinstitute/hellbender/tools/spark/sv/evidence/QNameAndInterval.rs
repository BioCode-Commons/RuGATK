//! Template names paired with the index of the selected SV interval.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, hopscotch_collection::HopscotchEntry};
use crate::hopscotch_collection_spark::{ioFailure, readInt, SparkElement};
use std::{fmt, io::{Read, Write}};

#[derive(Debug)]
pub struct QNameAndInterval {
    qName: Box<str>,
    hashVal: i32,
    intervalId: i32,
}

// The Kryo payload has a cached hash. QNameAndInterval.equals compares
// only the name bytes and interval, independently of that cache.
impl PartialEq for QNameAndInterval {
    fn eq(&self, other: &Self) -> bool {
        self.intervalId == other.intervalId && self.qName == other.qName
    }
}
impl Eq for QNameAndInterval {}

impl HopscotchEntry for QNameAndInterval {
    type Key = str;
    fn toKey(&self) -> &str {
        self.getKey()
    }
    fn keyHash(key: &str) -> i32 {
        <String as HopscotchEntry>::keyHash(key)
    }
}

impl QNameAndInterval {
    pub fn new(qName: &str, intervalId: i32) -> Self {
        let hashVal = Self::keyHash(qName) ^ 47i32.wrapping_mul(intervalId);
        Self { qName: qName.into(), hashVal, intervalId }
    }

    pub fn getKey(&self) -> &str { self.getQName() }
    pub fn getValue(&self) -> i32 { self.getIntervalId() }
    pub fn getQName(&self) -> &str { &self.qName }
    pub fn getIntervalId(&self) -> i32 { self.intervalId }
    pub fn hashCode(&self) -> i32 { self.hashVal }

    pub fn setValue(&self, _value: i32) -> HtsResult<i32> {
        Err(Failure(3, "java.lang.UnsupportedOperationException: Can't set QNameAndInterval.intervalId".into()))
    }

    pub fn writeQNames<'a>(
        writer: &mut impl Write,
        qNameFile: &str,
        qNames: impl IntoIterator<Item=&'a Self>,
    ) -> HtsResult<()> {
        let fail = |_| Failure(3,format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Can't write qname intervals file {qNameFile}"
        ));
        for item in qNames {
            writeln!(writer,"{item}").map_err(fail)?;
        }
        writer.flush().map_err(fail)
    }
}

impl SparkElement for QNameAndInterval {
    const CLASS: &'static str =
        "org.broadinstitute.hellbender.tools.spark.sv.evidence.QNameAndInterval";

    fn hashCode(&self) -> i32 { self.hashCode() }

    fn serialize(&self, out: &mut impl Write) -> HtsResult<()> {
        out.write_all(&(self.qName.len() as i32).to_be_bytes()).map_err(ioFailure)?;
        out.write_all(self.qName.as_bytes()).map_err(ioFailure)?;
        out.write_all(&self.hashVal.to_be_bytes()).map_err(ioFailure)?;
        out.write_all(&self.intervalId.to_be_bytes()).map_err(ioFailure)
    }

    fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let length = readInt(input)?;
        if length < 0 {
            return Err(Failure(3, format!("java.lang.NegativeArraySizeException: {length}")));
        }
        // Bound the initial allocation for corrupt or incomplete streams.
        let mut name = Vec::with_capacity((length as usize).min(256));
        input.take(length as u64).read_to_end(&mut name).map_err(ioFailure)?;
        if name.len() != length as usize {
            return Err(ioFailure(std::io::ErrorKind::UnexpectedEof.into()));
        }
        let qName = String::from_utf8(name)
            .map_err(|_| Failure(69, "Unsupported non-UTF-8 read name.".into()))?
            .into_boxed_str();
        let hashVal = readInt(input)?;
        let intervalId = readInt(input)?;
        Ok(Self { qName, hashVal, intervalId })
    }
}

impl fmt::Display for QNameAndInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.qName, self.intervalId)
    }
}
