//! Streaming Python example using the existing acknowledged FIFO transport.
use super::{write_read, HtsResult, ParsedArguments, ReadTraversal, SAMRecord};
use crate::streaming_python_script_executor::StreamingPythonScriptExecutor;

struct ExampleStreamingPythonExecutor {
    python: StreamingPythonScriptExecutor<Vec<u8>>,
    batch_size: i32,
    batch: Vec<Vec<u8>>,
    outstanding: bool,
}
impl ExampleStreamingPythonExecutor {
    fn start(
        a: &ParsedArguments<'_>,
        mut python: StreamingPythonScriptExecutor<Vec<u8>>,
        batch_size: i32,
    ) -> HtsResult<Self> {
        super::check_python_environment()?;
        let output = super::example_file(a, "output")?;
        python.start(&["-c".to_owned(), "import sys".to_owned(), output])?;
        let result = (|| -> HtsResult<()> {
            python.initStreamWriter(std::convert::identity)?;
            python.sendSynchronousCommand(concat!(
                "import tempfile\n",
                "pending = tempfile.SpooledTemporaryFile(max_size=1048576, mode='w+t')\n",
                "position = 0\n",
                "result = open(sys.argv[1], 'w')\n",
                "def write_batch(n):\n",
                "    global position\n",
                "    for _ in range(n):\n",
                "        pending.write(tool.readDataFIFO())\n",
                "        pending.write(tool.readDataFIFO())\n",
                "    pending.seek(position)\n",
                "    for _ in range(n):\n",
                "        result.write(pending.readline())\n",
                "    position = pending.tell()\n",
                "    pending.seek(0, 2)\n\n"
            ))?;
            Ok(())
        })();
        if result.is_err() {
            let _ = python.terminate();
            result?;
        }
        Ok(Self {
            python,
            batch_size,
            batch: Vec::new(),
            outstanding: false,
        })
    }
    fn wait(&mut self) -> HtsResult<()> {
        if std::mem::take(&mut self.outstanding) {
            self.python.waitForPreviousBatchCompletion()?;
        }
        Ok(())
    }
    fn send(&mut self) -> HtsResult<()> {
        self.wait()?;
        let n = self.batch.len();
        // The 4.7 example serializes two lines per item but writes one FIFO
        // line per item. Drain both to avoid a full pipe and preserve the
        // unread suffix across batches, spilling to disk for large inputs.
        let command = format!("write_batch({n})\n");
        self.python
            .startBatchWrite(&command, std::mem::take(&mut self.batch))?;
        self.outstanding = true;
        // Constructing the next batch in the upstream example validates its
        // capacity only after a nonempty batch has already been sent.
        if self.batch_size < 0 {
            self.wait()?;
            return Err(crate::failure::Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException: Illegal Capacity: {}",
                    self.batch_size
                ),
            ));
        }
        Ok(())
    }
    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        if self.batch.len() as i32 == self.batch_size {
            self.send()?;
        }
        let mut row = Vec::new();
        write_read(&mut row, &read, format_args!("Read"))?;
        self.batch.push(row);
        Ok(())
    }
    fn close(&mut self) -> HtsResult<()> {
        let flushed = (|| {
            if !self.batch.is_empty() {
                self.send()?;
            }
            self.wait()
        })();
        let closed = self
            .python
            .sendSynchronousCommand("result.close()\npending.close()\n")
            .map(|_| ());
        flushed.and(closed).and(self.python.terminate())
    }
}
pub(super) fn run(
    a: &ParsedArguments<'_>,
    reads: ReadTraversal<'_>,
    python: StreamingPythonScriptExecutor<Vec<u8>>,
    batch_size: i32,
) -> HtsResult<()> {
    type State = ExampleStreamingPythonExecutor;
    reads.traverse_partial(
        a,
        |_| State::start(a, python, batch_size),
        |_| Ok(()),
        State::apply,
        State::close,
        |_, _| false,
    )?;
    println!("Tool returned:\ntrue");
    Ok(())
}
