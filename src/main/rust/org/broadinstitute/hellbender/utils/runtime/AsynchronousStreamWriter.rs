//! Submit one batch at a time to a background writer. A completed batch
//! continues to occupy its slot until its result and final flush succeed.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    process_controller_base::{gatk, ioReason},
};
use std::{
    io::{self, Write},
    panic::{catch_unwind, AssertUnwindSafe},
    sync::{
        atomic::{AtomicU8, Ordering},
        mpsc::{self, Receiver},
        Arc, Mutex,
    },
    thread,
};

pub type BatchTask = Box<dyn FnOnce() + Send>;

/// The Java method only hands out a Future after get() has succeeded.
#[derive(Debug)]
pub struct CompletedBatch(i32);

impl CompletedBatch {
    pub fn get(&self) -> i32 {
        self.0
    }
    pub fn isDone(&self) -> bool {
        true
    }
    pub fn isCancelled(&self) -> bool {
        false
    }
    pub fn cancel(&self, _mayInterruptIfRunning: bool) -> bool {
        false
    }
}

const QUEUED: u8 = 0;
const RUNNING: u8 = 1;
const FINISHED: u8 = 2;
const CANCELLED: u8 = 3;

type Outcome = Result<i32, String>;
enum Batch {
    Submitted(Arc<AtomicU8>, Receiver<Outcome>),
    Retrieved(Outcome),
}

pub struct AsynchronousStreamWriter<T> {
    executorService: Box<dyn FnMut(BatchTask) -> io::Result<()> + Send>,
    streamWriter: Arc<Mutex<Box<dyn Write + Send>>>,
    itemSerializer: Arc<dyn Fn(T) -> Vec<u8> + Send + Sync>,
    previousBatch: Option<Batch>,
}

impl<T: Send + 'static> AsynchronousStreamWriter<T> {
    pub fn new(
        executorService: impl FnMut(BatchTask) -> io::Result<()> + Send + 'static,
        streamWriter: impl Write + Send + 'static,
        itemSerializer: impl Fn(T) -> Vec<u8> + Send + Sync + 'static,
    ) -> Self {
        Self {
            executorService: Box::new(executorService),
            streamWriter: Arc::new(Mutex::new(Box::new(streamWriter))),
            itemSerializer: Arc::new(itemSerializer),
            previousBatch: None,
        }
    }

    /// Local callers can reuse one worker for successive batches. The worker
    /// starts on first submission and exits when its queue is disconnected.
    pub fn withStream(
        streamWriter: impl Write + Send + 'static,
        itemSerializer: impl Fn(T) -> Vec<u8> + Send + Sync + 'static,
    ) -> Self {
        let mut queue: Option<mpsc::Sender<BatchTask>> = None;
        let submit = move |task: BatchTask| {
            if queue.is_none() {
                let (sender, jobs) = mpsc::channel::<BatchTask>();
                thread::Builder::new()
                    .name("GATKProcessController".into())
                    .spawn(move || {
                        for job in jobs {
                            job();
                        }
                    })?;
                queue = Some(sender);
            }
            queue.as_ref().unwrap().send(task).map_err(|_| {
                io::Error::new(io::ErrorKind::BrokenPipe, "Stream writer worker terminated")
            })
        };
        Self::new(submit, streamWriter, itemSerializer)
    }

    pub fn startBatchWrite(&mut self, batchList: impl Into<Option<Vec<T>>>) -> HtsResult<()> {
        let batchList = batchList.into().ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
        })?;
        if batchList.is_empty() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: The collection is empty: collection must not be null or empty.".into()));
        }
        if self.previousBatch.is_some() {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Previous batch not yet complete".into(),
            ));
        }
        let state = Arc::new(AtomicU8::new(QUEUED));
        let workerState = Arc::clone(&state);
        let writer = Arc::clone(&self.streamWriter);
        let serializer = Arc::clone(&self.itemSerializer);
        let (tx, rx) = mpsc::channel();
        (self.executorService)(Box::new(move || {
            if workerState.compare_exchange(QUEUED, RUNNING, Ordering::AcqRel, Ordering::Acquire).is_err() {
                return;
            }
            let result = catch_unwind(AssertUnwindSafe(|| -> io::Result<i32> {
                let batchSize = batchList.len() as i32;
                let mut output = writer.lock().unwrap_or_else(|p| p.into_inner());
                for element in batchList {
                    output.write_all(&serializer(element))?;
                }
                output.flush()?;
                Ok(batchSize)
            }));
            let outcome = match result {
                Ok(Ok(size)) => Ok(size),
                Ok(Err(e)) => Err(format!(
                    "{}\nCaused by: java.io.IOException: {}",
                    gatk("IOException converting bytes for serialization"),
                    ioReason(&e)
                )),
                Err(payload) => Err(payload.downcast_ref::<String>().cloned().unwrap_or_else(|| {
                    payload.downcast_ref::<&str>().copied().unwrap_or("Background stream write failed").to_owned()
                })),
            };
            if workerState.compare_exchange(RUNNING, FINISHED, Ordering::AcqRel, Ordering::Acquire).is_ok() {
                let _ = tx.send(outcome);
            }
        }))
        .map_err(|e| Failure(3, format!("java.util.concurrent.RejectedExecutionException: {e}")))?;
        self.previousBatch = Some(Batch::Submitted(state, rx));
        Ok(())
    }

    pub fn waitForPreviousBatchCompletion(&mut self) -> HtsResult<Option<CompletedBatch>> {
        let Some(batch) = &mut self.previousBatch else {
            return Ok(None);
        };
        if let Batch::Submitted(_, rx) = batch {
            let result = rx.recv().unwrap_or_else(|_| Err("Background writer terminated".into()));
            *batch = Batch::Retrieved(result);
        }
        let size = match batch {
            Batch::Retrieved(Ok(size)) => *size,
            Batch::Retrieved(Err(cause)) => {
                let mut failure = gatk("Interrupted during background stream write");
                failure.2 = Some(format!("Caused by: java.util.concurrent.ExecutionException: {cause}"));
                return Err(failure);
            }
            Batch::Submitted(..) => unreachable!(),
        };
        // Java flushes once in the worker and once after Future.get().
        // A caller may retry this second flush without rewriting the batch.
        self.streamWriter.lock().unwrap_or_else(|p| p.into_inner()).flush().map_err(|e| {
            let mut failure = gatk("IOException waiting for asynchronous batch completion");
            failure.2 = Some(format!("Caused by: java.io.IOException: {}", ioReason(&e)));
            failure
        })?;
        self.previousBatch = None;
        Ok(Some(CompletedBatch(size)))
    }

    pub fn terminate(&mut self) -> bool {
        let Some(Batch::Submitted(state, _)) = self.previousBatch.take() else {
            return true;
        };
        if state.load(Ordering::Acquire) == FINISHED {
            return true;
        }
        eprintln!("Cancelling outstanding asynchronous writing");
        // Cancellation invalidates the future immediately. A blocking write
        // may finish later, just as with a non-interruptible Java stream.
        state.fetch_update(Ordering::AcqRel, Ordering::Acquire, |v| {
            matches!(v, QUEUED | RUNNING).then_some(CANCELLED)
        }).is_ok()
    }
}

impl AsynchronousStreamWriter<String> {
    pub fn stringSerializer(item: String) -> Vec<u8> {
        item.into_bytes()
    }
}
