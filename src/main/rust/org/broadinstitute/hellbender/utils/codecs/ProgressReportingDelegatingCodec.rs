//! Progress reporting around the original codec's record and location decoders.
#![allow(non_snake_case)]

use crate::{command_line_program_native::infoEnabled, failure::Failure, progress_meter::ProgressMeter};
use ruhtsjdk::htsjdk::{
    samtools::util::{BlockCompressedInputStream, Locatable, LocationAware},
    tribble::{
        index::{tabix::TabixFormat, FactoryCodec},
        CodecSource, FeatureCodec, FeatureCodecHeader, TribbleException,
    },
};
use std::{
    cell::RefCell,
    io::{self, Read, Write},
    rc::Rc,
};

pub struct ProgressReportingDelegatingCodec<C> {
    delegatee: Option<C>,
    pm: Option<ProgressMeter<'static>>,
}

impl<C: FeatureCodec> Default for ProgressReportingDelegatingCodec<C> {
    fn default() -> Self {
        Self::new()
    }
}

#[cold]
fn missing() -> Failure {
    Failure(
        3,
        "java.lang.IllegalStateException: this codec cannot be used without a delegatee.".into(),
    )
}

impl<C: FeatureCodec> ProgressReportingDelegatingCodec<C> {
    /// FeatureManager also constructs an unbound codec to call canDecode().
    pub fn new() -> Self {
        Self { delegatee: None, pm: None }
    }

    pub fn with_delegatee(
        delegatee: Option<C>,
        secondsBetweenUpdates: f64,
    ) -> Result<Self, Failure> {
        let mut pm = ProgressMeter::new(secondsBetweenUpdates)?;
        pm.setLogger(|message| {
            if infoEnabled() {
                let _ = writeln!(io::stderr().lock(), "INFO  ProgressMeter - {message}");
            }
        });
        Ok(Self { delegatee, pm: Some(pm) })
    }

    pub fn getDelegatee(&self) -> Option<&C> {
        self.delegatee.as_ref()
    }

    fn delegate(&self) -> Result<&C, Failure> {
        self.getDelegatee().ok_or_else(missing)
    }

    pub fn canDecode(&self, path: &str) -> bool {
        self.getDelegatee().is_some_and(|c| c.canDecode(path))
    }

    pub fn getFeatureType(&self) -> Result<&'static str, Failure> {
        Ok(self.delegate()?.getFeatureType())
    }

    pub fn getTabixFormat(&self) -> io::Result<TabixFormat> {
        self.delegate().map_err(io::Error::other)?.getTabixFormat().map_err(io::Error::other)
    }

    pub fn makeSourceFromStream<R: Read>(&self, input: R) -> io::Result<C::Source<R>> {
        self.delegate().map_err(io::Error::other)?.makeSourceFromStream(input)
    }

    pub fn makeIndexableSourceFromStream<R: Read>(
        &self, input: R,
    ) -> io::Result<C::IndexableSource<R>> {
        self.delegate().map_err(io::Error::other)?.makeIndexableSourceFromStream(input)
    }

    pub fn readHeader<S: CodecSource<C>>(
        &mut self, source: &mut S,
    ) -> io::Result<FeatureCodecHeader<C::Header>> {
        self.delegatee.as_mut().ok_or_else(missing).map_err(io::Error::other)?.readHeader(source)
    }

    pub fn decode<S: CodecSource<C>>(&mut self, source: &mut S) -> io::Result<Option<C::Record>> {
        self.measured(|c| c.decode(source))
    }

    pub fn decodeLoc<S: CodecSource<C>>(&mut self, source: &mut S) -> io::Result<Option<C::Record>> {
        self.measured(|c| c.decodeLoc(source))
    }

    fn measured(
        &mut self, read: impl FnOnce(&mut C) -> io::Result<Option<C::Record>>,
    ) -> io::Result<Option<C::Record>> {
        let c = self.delegatee.as_mut().ok_or_else(missing).map_err(io::Error::other)?;
        let pm = self.pm.as_mut().ok_or_else(missing).map_err(io::Error::other)?;
        if !pm.started() {
            pm.start().map_err(io::Error::other)?;
        }
        // A null return still counts as one successful decode. A failed
        // decode does not. Resolve the location only at a time check.
        let record = read(c)?;
        pm.update(|| {
            Ok(record.as_ref().map(|r| {
                (r.getContig().unwrap_or("null").to_owned(), r.getStart())
            }))
        }).map_err(io::Error::other)?;
        Ok(record)
    }

    pub fn isDone<S: CodecSource<C>>(&mut self, source: &mut S) -> io::Result<bool> {
        let done = self.delegate().map_err(io::Error::other)?.isDone(source)?;
        if done {
            if let Some(pm) = self.pm.as_mut().filter(|pm| pm.started()) {
                pm.stop().map_err(io::Error::other)?;
            }
        }
        Ok(done)
    }

    pub fn close<S: CodecSource<C>>(&self, source: &mut S) -> Result<(), Failure> {
        self.delegate()?.close(source);
        Ok(())
    }

    /// Only a bound codec can implement the infallible getFeatureType() and
    /// close() signatures of RuHTSJDK. Check the invariant at this boundary.
    pub fn intoFactoryCodec(
        self,
    ) -> Result<impl FactoryCodec<Record = C::Record, Header = C::Header>, Failure>
    where
        C: FactoryCodec,
    {
        self.delegate()?;
        Ok(IndexCodec(Rc::new(RefCell::new(self))))
    }
}

// CodecSource::sourceDone and closeSource receive no codec argument. Share
// one state per index operation so those calls also reach the delegate,
// including any records it still holds after the input stream reaches EOF.
type Shared<C> = Rc<RefCell<ProgressReportingDelegatingCodec<C>>>;
struct IndexCodec<C>(Shared<C>);
struct Source<C, S> {
    inner: S,
    owner: Option<Shared<C>>,
}

impl<C> IndexCodec<C> {
    fn bind<S>(&self, inner: S) -> Source<C, S> {
        Source { inner, owner: Some(Rc::clone(&self.0)) }
    }
}

impl<C, S: LocationAware> LocationAware for Source<C, S> {
    fn getPosition(&self) -> i64 {
        self.inner.getPosition()
    }
}

impl<C: FeatureCodec, S: CodecSource<C>> CodecSource<IndexCodec<C>> for Source<C, S> {
    type Input = S::Input;

    fn fromStream(input: S::Input) -> io::Result<Self> {
        Ok(Self { inner: S::fromStream(input)?, owner: None })
    }

    fn decodeRecord(&mut self, codec: &mut IndexCodec<C>) -> io::Result<Option<C::Record>> {
        codec.0.borrow_mut().decode(&mut self.inner)
    }

    fn decodeLocation(&mut self, codec: &mut IndexCodec<C>) -> io::Result<Option<C::Record>> {
        codec.0.borrow_mut().decodeLoc(&mut self.inner)
    }

    fn readSourceHeader(
        &mut self, codec: &mut IndexCodec<C>,
    ) -> io::Result<FeatureCodecHeader<C::Header>> {
        codec.0.borrow_mut().readHeader(&mut self.inner)
    }

    fn sourceDone(&mut self) -> io::Result<bool> {
        match &self.owner {
            Some(owner) => owner.borrow_mut().isDone(&mut self.inner),
            None => self.inner.sourceDone(),
        }
    }

    fn closeSource(&mut self) {
        match &self.owner {
            Some(owner) => owner.borrow().close(&mut self.inner).expect("bound codec"),
            None => self.inner.closeSource(),
        }
    }
}

impl<C: FeatureCodec> FeatureCodec for IndexCodec<C> {
    type Record = C::Record;
    type Header = C::Header;
    type Source<R: Read> = Source<C, C::Source<R>>;
    type IndexableSource<R: Read> = Source<C, C::IndexableSource<R>>;

    fn getFeatureType(&self) -> &'static str {
        self.0.borrow().getFeatureType().expect("bound codec")
    }

    fn canDecode(&self, path: &str) -> bool {
        self.0.borrow().canDecode(path)
    }

    fn makeSourceFromStream<R: Read>(&self, input: R) -> io::Result<Self::Source<R>> {
        Ok(self.bind(self.0.borrow().makeSourceFromStream(input)?))
    }

    fn makeIndexableSourceFromStream<R: Read>(&self, input: R) -> io::Result<Self::IndexableSource<R>> {
        Ok(self.bind(self.0.borrow().makeIndexableSourceFromStream(input)?))
    }

    fn getTabixFormat(&self) -> Result<TabixFormat, TribbleException> {
        self.0.borrow().getDelegatee().expect("bound codec").getTabixFormat()
    }
    // Like the original decorator, inherit FeatureCodec.getPathToDataFile().
}

type Bgzf = BlockCompressedInputStream<'static>;

impl<C: FactoryCodec> FactoryCodec for IndexCodec<C> {
    fn makeFactoryBgzfSource(&self, input: Bgzf) -> io::Result<Self::IndexableSource<Bgzf>> {
        let codec = self.0.borrow();
        let inner = codec.getDelegatee().expect("bound codec").makeFactoryBgzfSource(input)?;
        Ok(self.bind(inner))
    }
}
