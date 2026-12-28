//! GenomicsDB 1.5.5, loader/load_operators.cc, LoaderArrayWriter.
//! Sparse cells are ordered by column then sample row. A spanning record
//! also has a reverse END cell. Its payload is retained once, until emitted.
use std::collections::{BTreeMap, HashMap};
use std::io::{self, ErrorKind};

type Key = (i64, i64);
struct Cell<T> {
    end: i64,
    data: T,
}

// With one sorted input per sample, at most one cell per row is pending.
// A spanning cell becomes its own reverse copy when its start is emitted.
// Only keys move in the tournament tree. An EMPTY leaf has no pending
// output, but may still hold a retired allocation for that row's decoder.
struct PendingRows<T> {
    cells: Vec<Option<Cell<T>>>,
    keys: Vec<Key>,
}

// Dense row numbers are strictly smaller than i64::MAX, so even the last
// representable column sorts before this marker.
const EMPTY: Key = (i64::MAX, i64::MAX);

impl<T> PendingRows<T> {
    fn new(rows: usize) -> Self {
        Self {
            cells: (0..rows).map(|_| None).collect(),
            keys: vec![EMPTY; 2 * rows],
        }
    }

    // Leaves occupy [rows, 2*rows), including for non-power-of-two counts.
    // Index 1 contains the first pending (column, row) in disk order.
    #[inline]
    fn update(&mut self, row: usize, key: Key) {
        let mut i = self.cells.len() + row;
        self.keys[i] = key;
        while i > 1 {
            i /= 2;
            let winner = self.keys[2 * i].min(self.keys[2 * i + 1]);
            if self.keys[i] == winner {
                break;
            }
            self.keys[i] = winner;
        }
    }

    fn drain_through<F>(&mut self, through: Key, sink: &mut F) -> io::Result<()>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        loop {
            let (col, row) = self.keys[1];
            if (col, row) == EMPTY || (col, row) > through {
                return Ok(());
            }
            let i = row as usize;
            let cell = self.cells[i]
                .as_mut()
                .ok_or_else(|| invalid("No pending cell"))?;
            sink(row, col, cell.end, &cell.data)?;
            if cell.end > col {
                let end = cell.end;
                cell.end = col;
                self.update(i, (end, row));
            } else {
                self.update(i, EMPTY);
            }
        }
    }

    fn operate<F>(&mut self, row: i64, begin: i64, cell: Cell<T>, sink: &mut F) -> io::Result<Option<T>>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        if row >= self.cells.len() as i64 {
            return Err(invalid("GenomicsDB row outside the import plan"));
        }
        self.drain_through((begin - 1, row), sink)?;
        // The previous start in this row was strictly before begin, so it
        // has already drained. Only a reverse END >= begin can survive.
        let i = row as usize;
        if self.keys[self.cells.len() + i] != EMPTY {
            let old = self.cells[i].as_ref().ok_or_else(|| invalid("No pending cell"))?;
            if old.end >= begin {
                return Err(invalid("Invalid overlapping GenomicsDB cells"));
            }
            if old.end != begin - 1 {
                sink(row, begin - 1, old.end, &old.data)?;
            }
        }
        // At this point either drain_through wrote the last cell for this
        // row, or its remaining reverse END was resolved immediately above.
        let retired = self.cells[i].replace(cell).map(|old| old.data);
        self.update(i, (begin, row));
        Ok(retired)
    }
}

pub struct LoaderArrayWriter<T> {
    dense: Option<PendingRows<T>>,
    pending: BTreeMap<Key, Cell<T>>,
    last_end_position_for_row: HashMap<i64, i64>,
    previous: Option<Key>,
    failed: bool,
}

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}

impl<T> Default for LoaderArrayWriter<T> {
    fn default() -> Self {
        Self {
            dense: None,
            pending: BTreeMap::new(),
            last_end_position_for_row: HashMap::new(),
            previous: None,
            failed: false,
        }
    }
}

impl<T> LoaderArrayWriter<T> {
    /// Known contiguous sample rows only. Keep the sparse implementation for
    /// arbitrary row identifiers and avoid large eager allocations on wide imports.
    pub(crate) fn with_rows(rows: usize) -> Self {
        Self {
            dense: (1..=65_536).contains(&rows).then(|| PendingRows::new(rows)),
            ..Self::default()
        }
    }

    /// Consume one ordered, forward cell. The sink receives row, column,
    /// END and payload. END points back to the original start for a copy.
    pub fn operate<F>(
        &mut self,
        row: i64,
        begin: i64,
        end: i64,
        data: T,
        sink: &mut F,
    ) -> io::Result<()>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        self.operate_reusing(row, begin, end, data, sink).map(drop)
    }

    /// A dense batch can give the decoder its previous payload back after
    /// the final sink call. Sparse rows retain their original ownership.
    pub(crate) fn operate_reusing<F>(
        &mut self,
        row: i64,
        begin: i64,
        end: i64,
        data: T,
        sink: &mut F,
    ) -> io::Result<Option<T>>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        if self.failed {
            return Err(invalid("A prior fragment write failed"));
        }
        self.failed = true;
        if row < 0 || begin < 0 || end < begin || self.previous.is_some_and(|p| p >= (begin, row)) {
            return Err(invalid("Invalid or unordered GenomicsDB input cell"));
        }
        if let Some(dense) = &mut self.dense {
            let retired = dense.operate(row, begin, Cell { end, data }, sink)?;
            self.previous = Some((begin, row));
            self.failed = false;
            return Ok(retired);
        }
        // Retain pending cells beyond (begin-1,row). A previous deletion
        // in this row can end at the preceding column after truncation.
        let through = (begin - 1, row);
        while self
            .pending
            .first_key_value()
            .is_some_and(|(&k, _)| k <= through)
        {
            self.write_top_element_to_disk(sink)?;
        }
        if let Some(&last) = self.last_end_position_for_row.get(&row) {
            if last >= begin {
                let old = self
                    .pending
                    .remove(&(last, row))
                    .ok_or_else(|| invalid("Missing spanning END cell"))?;
                if old.end >= begin {
                    return Err(invalid("Invalid overlapping GenomicsDB cells"));
                }
                if old.end != begin - 1 {
                    sink(row, begin - 1, old.end, &old.data)?;
                }
            }
        }
        if self
            .pending
            .insert((begin, row), Cell { end, data })
            .is_some()
        {
            return Err(invalid("Duplicate GenomicsDB input position"));
        }
        self.previous = Some((begin, row));
        self.last_end_position_for_row.insert(row, end);
        self.failed = false;
        Ok(None)
    }

    fn write_top_element_to_disk<F>(&mut self, sink: &mut F) -> io::Result<()>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        let ((col, row), mut cell) = self
            .pending
            .pop_first()
            .ok_or_else(|| invalid("No pending cell"))?;
        sink(row, col, cell.end, &cell.data)?;
        if cell.end > col {
            let end = cell.end;
            cell.end = col;
            if self.pending.insert((end, row), cell).is_some() {
                return Err(invalid("Conflicting GenomicsDB END cell"));
            }
        }
        Ok(())
    }

    pub fn finish<F>(mut self, sink: &mut F) -> io::Result<()>
    where
        F: FnMut(i64, i64, i64, &T) -> io::Result<()>,
    {
        if self.failed {
            return Err(invalid("Cannot finish a failed fragment"));
        }
        if let Some(dense) = &mut self.dense {
            return dense.drain_through(EMPTY, sink);
        }
        while !self.pending.is_empty() {
            self.write_top_element_to_disk(sink)?;
        }
        Ok(())
    }
}
