//! GATK's ordered, immutable sample list. Names retain Java UTF-16 code units.
#![allow(non_snake_case)]
use std::sync::Arc;

pub type SampleName = Arc<[u16]>;

#[derive(Debug, PartialEq, Eq)]
pub enum SampleListError {
    IllegalArgumentException(String),
    NoSuchElementException(&'static str),
    UnsupportedOperationException(&'static str),
}
pub type SampleResult<T> = Result<T, SampleListError>;

pub(crate) fn illegal(message: impl Into<String>) -> SampleListError {
    SampleListError::IllegalArgumentException(message.into())
}

pub(crate) const NULL_OBJECT: &str = "Null object is not allowed here.";

pub trait SampleList {
    fn numberOfSamples(&self) -> i32;
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32>;
    fn getSample(&self, sampleIndex: i32) -> SampleResult<&[u16]>;

    fn asListOfSamples(&self) -> SampleListView<'_, Self>
    where
        Self: Sized,
    {
        SampleListView(self)
    }
    fn asSetOfSamples(&self) -> SampleSetView<'_, Self>
    where
        Self: Sized,
    {
        SampleSetView(self)
    }
}

pub struct SampleListView<'a, S: SampleList + ?Sized>(&'a S);
impl<'a, S: SampleList + ?Sized> SampleListView<'a, S> {
    pub fn size(&self) -> i32 {
        self.0.numberOfSamples()
    }
    pub fn get(&self, index: i32) -> SampleResult<&'a [u16]> {
        self.0.getSample(index)
    }
}

pub struct SampleSetView<'a, S: SampleList + ?Sized>(&'a S);
impl<'a, S: SampleList + ?Sized> SampleSetView<'a, S> {
    pub fn size(&self) -> i32 {
        self.0.numberOfSamples()
    }
    pub fn contains(&self, name: Option<&[u16]>) -> SampleResult<bool> {
        match name {
            Some(n) => Ok(self.0.indexOfSample(Some(n))? >= 0),
            None => Ok(false),
        }
    }
    pub fn iterator(&self) -> SampleIterator<'a, S> {
        SampleIterator {
            samples: self.0,
            index: 0,
        }
    }
}
pub struct SampleIterator<'a, S: SampleList + ?Sized> {
    samples: &'a S,
    index: i32,
}
impl<'a, S: SampleList + ?Sized> SampleIterator<'a, S> {
    pub fn hasNext(&self) -> bool {
        self.index < self.samples.numberOfSamples()
    }
    // Java Iterator.next() throws when exhausted; the result preserves that exception.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> SampleResult<&'a [u16]> {
        if !self.hasNext() {
            return Err(SampleListError::NoSuchElementException(
                "iterating beyond sample list end",
            ));
        }
        let index = self.index;
        self.index += 1;
        self.samples.getSample(index)
    }
    pub fn remove(&mut self) -> SampleResult<()> {
        Err(SampleListError::UnsupportedOperationException(
            "unsupported operation exception",
        ))
    }
}
pub fn equals(
    first: Option<&dyn SampleList>,
    second: Option<&dyn SampleList>,
) -> SampleResult<bool> {
    let first = first.ok_or_else(|| illegal("first list is null"))?;
    let second = second.ok_or_else(|| illegal("second list is null"))?;
    let count = first.numberOfSamples();
    if count != second.numberOfSamples() {
        return Ok(false);
    }
    for i in 0..count {
        if first.getSample(i)? != second.getSample(i)? {
            return Ok(false);
        }
    }
    Ok(true)
}

pub struct EmptySampleList;
static EMPTY_LIST: EmptySampleList = EmptySampleList;
pub fn emptySampleList() -> &'static EmptySampleList {
    &EMPTY_LIST
}
impl SampleList for EmptySampleList {
    fn numberOfSamples(&self) -> i32 {
        0
    }
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32> {
        sample.ok_or_else(|| illegal(NULL_OBJECT))?;
        Ok(-1)
    }
    fn getSample(&self, _sampleIndex: i32) -> SampleResult<&[u16]> {
        Err(illegal("index is out of valid range"))
    }
}
pub struct SingletonSampleList(SampleName);
pub fn singletonSampleList(name: Option<SampleName>) -> SampleResult<SingletonSampleList> {
    name.map(SingletonSampleList)
        .ok_or_else(|| illegal("the sample name cannot be null"))
}
impl SampleList for SingletonSampleList {
    fn numberOfSamples(&self) -> i32 {
        1
    }
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32> {
        Ok(if sample == Some(self.0.as_ref()) {
            0
        } else {
            -1
        })
    }
    fn getSample(&self, index: i32) -> SampleResult<&[u16]> {
        if index == 0 {
            Ok(&self.0)
        } else {
            Err(illegal("index is out of bounds"))
        }
    }
}
