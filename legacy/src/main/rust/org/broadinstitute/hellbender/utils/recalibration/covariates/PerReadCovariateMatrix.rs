//! Mutable BQSR event, read-position, and covariate arrays.
#![allow(non_snake_case)]

use crate::{covariate_key_cache::CovariateKeyCache, event_type::EventType};
use std::{cell::RefCell, rc::Rc};

#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum MatrixError {
    NullObject,
    NegativeArraySize(i32),
    IndexOutOfBounds { index: i32, length: usize },
    NullEvent,
    NullPlane,
    NullRow,
}

/// Fixed-size shared Java array. Independent handles may read and update the same slots.
pub struct NativeArray<T>(RefCell<Box<[T]>>);

impl<T> NativeArray<T> {
    pub fn new(elements: Vec<T>) -> Rc<Self> {
        Rc::new(Self(RefCell::new(elements.into_boxed_slice())))
    }
    pub fn len(&self) -> usize {
        self.0.borrow().len()
    }
    pub fn is_empty(&self) -> bool {
        self.0.borrow().is_empty()
    }
    pub fn set(&self, i: i32, value: T) -> Result<(), MatrixError> {
        let mut slots = self.0.borrow_mut();
        let pos = index(i, slots.len())?;
        slots[pos] = value;
        Ok(())
    }
}
impl<T: Clone> NativeArray<T> {
    pub fn get(&self, i: i32) -> Result<T, MatrixError> {
        let slots = self.0.borrow();
        Ok(slots[index(i, slots.len())?].clone())
    }
}
pub type Row = Rc<NativeArray<i32>>;
pub type Plane = Rc<NativeArray<Option<Row>>>;
pub type Cube = Rc<NativeArray<Option<Plane>>>;

/// Supply the native or runtime array operations. Reads return the original array handle.
pub trait MatrixStorage {
    type Cube: Clone;
    type Plane;
    type Row;
    type Error: From<MatrixError>;

    fn cache_miss(&mut self, _length: i32, _cache_size: usize) -> Result<(), Self::Error> {
        Ok(())
    }
    fn allocate(&mut self, length: i32, width: i32) -> Result<Self::Cube, Self::Error>;
    fn plane(&mut self, cube: &Self::Cube, event: EventType) -> Result<Self::Plane, Self::Error>;
    fn row(&mut self, plane: &Self::Plane, offset: i32) -> Result<Self::Row, Self::Error>;
    fn write(
        &mut self,
        cube: &Self::Cube,
        event: EventType,
        offset: i32,
        index: i32,
        value: i32,
    ) -> Result<(), Self::Error>;
}

pub struct NativeArrays;
fn index(i: i32, length: usize) -> Result<usize, MatrixError> {
    if (i as usize) < length {
        Ok(i as usize)
    } else {
        Err(MatrixError::IndexOutOfBounds { index: i, length })
    }
}

impl MatrixStorage for NativeArrays {
    type Cube = Cube;
    type Plane = Option<Plane>;
    type Row = Option<Row>;
    type Error = MatrixError;

    fn allocate(&mut self, length: i32, width: i32) -> Result<Cube, MatrixError> {
        let length = usize::try_from(length).map_err(|_| MatrixError::NegativeArraySize(length))?;
        let width = usize::try_from(width).map_err(|_| MatrixError::NegativeArraySize(width))?;
        let mut events = Vec::new();
        for _ in [
            EventType::BASE_SUBSTITUTION,
            EventType::BASE_INSERTION,
            EventType::BASE_DELETION,
        ] {
            let rows = (0..length)
                .map(|_| Some(NativeArray::new(vec![0; width])))
                .collect();
            events.push(Some(NativeArray::new(rows)));
        }
        Ok(NativeArray::new(events))
    }

    fn plane(&mut self, cube: &Cube, event: EventType) -> Result<Option<Plane>, MatrixError> {
        cube.get(event as i32)
    }
    fn row(&mut self, plane: &Option<Plane>, offset: i32) -> Result<Option<Row>, MatrixError> {
        plane.as_ref().ok_or(MatrixError::NullPlane)?.get(offset)
    }
    fn write(
        &mut self,
        cube: &Cube,
        event: EventType,
        offset: i32,
        column: i32,
        value: i32,
    ) -> Result<(), MatrixError> {
        let plane = self.plane(cube, event)?;
        let row = self.row(&plane, offset)?.ok_or(MatrixError::NullRow)?;
        row.set(column, value)
    }
}

pub struct PerReadCovariateMatrix<M = Cube> {
    covariates: M,
    currentCovariateIndex: i32,
}
impl<M: Clone> PerReadCovariateMatrix<M> {
    pub fn new<S: MatrixStorage<Cube = M>>(
        readLength: i32,
        numberOfCovariates: i32,
        keysCache: Option<&mut CovariateKeyCache<M>>,
        storage: &mut S,
    ) -> Result<Self, S::Error> {
        let cache = keysCache.ok_or(MatrixError::NullObject)?;
        let covariates = if let Some(keys) = cache.get(readLength) {
            keys.clone()
        } else {
            storage.cache_miss(readLength, cache.size())?;
            let keys = storage.allocate(readLength, numberOfCovariates)?;
            cache
                .put(readLength, Some(keys.clone()))
                .map_err(|_| MatrixError::NullObject)?;
            keys
        };
        Ok(Self {
            covariates,
            currentCovariateIndex: 0,
        })
    }

    pub fn into_array(self) -> M {
        self.covariates
    }

    /// Reborrow the same array and the current column held by a runtime wrapper.
    pub fn from_array(covariates: M, currentCovariateIndex: i32) -> Self {
        Self {
            covariates,
            currentCovariateIndex,
        }
    }
    pub fn setCovariateIndex(&mut self, index: i32) {
        self.currentCovariateIndex = index;
    }
    pub fn current_covariate_index(&self) -> i32 {
        self.currentCovariateIndex
    }

    pub fn addCovariate<S: MatrixStorage<Cube = M>>(
        &self,
        mismatch: i32,
        insertion: i32,
        deletion: i32,
        readOffset: i32,
        storage: &mut S,
    ) -> Result<(), S::Error> {
        for (event, value) in [
            (EventType::BASE_SUBSTITUTION, mismatch),
            (EventType::BASE_INSERTION, insertion),
            (EventType::BASE_DELETION, deletion),
        ] {
            storage.write(
                &self.covariates,
                event,
                readOffset,
                self.currentCovariateIndex,
                value,
            )?;
        }
        Ok(())
    }
    pub fn getMatrixForErrorModel<S: MatrixStorage<Cube = M>>(
        &self,
        errorModel: Option<EventType>,
        storage: &mut S,
    ) -> Result<S::Plane, S::Error> {
        storage.plane(&self.covariates, errorModel.ok_or(MatrixError::NullEvent)?)
    }
    pub fn getCovariatesAtOffset<S: MatrixStorage<Cube = M>>(
        &self,
        readPosition: i32,
        errorModel: Option<EventType>,
        storage: &mut S,
    ) -> Result<S::Row, S::Error> {
        let plane = self.getMatrixForErrorModel(errorModel, storage)?;
        storage.row(&plane, readPosition)
    }
    pub fn getMismatchMatrix<S: MatrixStorage<Cube = M>>(
        &self,
        storage: &mut S,
    ) -> Result<S::Plane, S::Error> {
        self.getMatrixForErrorModel(Some(EventType::BASE_SUBSTITUTION), storage)
    }
    pub fn getMismatchCovariatesAtOffset<S: MatrixStorage<Cube = M>>(
        &self,
        readPosition: i32,
        storage: &mut S,
    ) -> Result<S::Row, S::Error> {
        self.getCovariatesAtOffset(readPosition, Some(EventType::BASE_SUBSTITUTION), storage)
    }
    pub fn getInsertionMatrix<S: MatrixStorage<Cube = M>>(
        &self,
        storage: &mut S,
    ) -> Result<S::Plane, S::Error> {
        self.getMatrixForErrorModel(Some(EventType::BASE_INSERTION), storage)
    }
    pub fn getInsertionCovariatesAtOffset<S: MatrixStorage<Cube = M>>(
        &self,
        readPosition: i32,
        storage: &mut S,
    ) -> Result<S::Row, S::Error> {
        self.getCovariatesAtOffset(readPosition, Some(EventType::BASE_INSERTION), storage)
    }
    pub fn getDeletionMatrix<S: MatrixStorage<Cube = M>>(
        &self,
        storage: &mut S,
    ) -> Result<S::Plane, S::Error> {
        self.getMatrixForErrorModel(Some(EventType::BASE_DELETION), storage)
    }
    pub fn getDeletionCovariatesAtOffset<S: MatrixStorage<Cube = M>>(
        &self,
        readPosition: i32,
        storage: &mut S,
    ) -> Result<S::Row, S::Error> {
        self.getCovariatesAtOffset(readPosition, Some(EventType::BASE_DELETION), storage)
    }
}
