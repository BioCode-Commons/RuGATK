//! Fixed-width GATK report tables. Keep formatted input for the existing
//! streaming consumers, retaining boxed types for explicitly edited cells.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_report_column::GATKReportColumn,
    gatk_report_column_format::GATKReportColumnFormat,
    gatk_report_data_type::{GATKReportDataType as Type, Value},
    gatk_report_version::GATKReportVersion,
    text_formatting_utils::{getWordStarts, splitFixedWidth},
    variant_walker::native::user,
};
use rupicard_jdk::java::{
    lang::{double, integer::parseInt, j_str::JStr},
    util::formatter::{DoubleFormat, FormatError},
};
use std::{
    borrow::Cow,
    cmp::Ordering,
    collections::HashMap,
    io::{self, Write},
    sync::OnceLock,
};

#[derive(Clone, Copy)]
struct TableDataHeaderFields(usize);
impl TableDataHeaderFields {
    const COLS: Self = Self(2);
    const ROWS: Self = Self(3);
    const FORMAT_START: Self = Self(4);

    fn index(self) -> usize {
        self.0
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Sorting {
    SORT_BY_ROW,
    SORT_BY_COLUMN,
    DO_NOT_SORT,
}

#[derive(Clone, Copy)]
struct TableNameHeaderFields(usize);
impl TableNameHeaderFields {
    const NAME: Self = Self(2);
    const DESCRIPTION: Self = Self(3);

    fn index(self) -> usize {
        self.0
    }
}

/// Distinguish Java's Integer and Long, in particular for increment().
#[derive(Clone, Debug)]
pub(crate) enum Cell<'a> {
    Null,
    Boolean(bool),
    Character(u16),
    Byte(i8),
    Short(i16),
    Integer(i32),
    Long(i64),
    Float(f32),
    Double(f64),
    String(Cow<'a, str>),
}

impl<'a> From<Value<'a>> for Cell<'a> {
    fn from(value: Value<'a>) -> Self {
        match value {
            Value::Boolean(b) => Self::Boolean(b),
            Value::Character(c) => Self::Character(c),
            Value::Decimal(n) => Self::Double(n),
            Value::Integer(n) => Self::Long(n),
            Value::String(s) => Self::String(Cow::Borrowed(s)),
        }
    }
}

impl<'a> Cell<'a> {
    fn asValue(&self) -> Option<Value<'_>> {
        Some(match self {
            Self::Null => return None,
            Self::String(s) => Value::String(s),
            Self::Byte(n) => Value::Integer(i64::from(*n)),
            Self::Short(n) => Value::Integer(i64::from(*n)),
            Self::Integer(n) => Value::Integer(i64::from(*n)),
            Self::Long(n) => Value::Integer(*n),
            Self::Float(n) => Value::Decimal(f64::from(*n)),
            Self::Double(n) => Value::Decimal(*n),
            Self::Boolean(b) => Value::Boolean(*b),
            Self::Character(c) => Value::Character(*c),
        })
    }

    fn javaText(&self) -> Cow<'_, str> {
        match self {
            Self::String(s) => Cow::Borrowed(s),
            Self::Float(n) => Cow::Owned(double::floatToString(*n)),
            Self::Null => Cow::Borrowed("null"),
            _ => Cow::Owned(self.asValue().unwrap().to_string()),
        }
    }

    pub(crate) fn formatted(&self, ty: Type, format: &str) -> HtsResult<String> {
        if let Some(Value::Decimal(value)) = self.asValue() {
            if !value.is_finite() {
                return Ok(self.javaText().into_owned());
            }
            let pattern = if ty == Type::Unknown { "%.8f" } else { format };
            return decimal(pattern, value)
                .map_err(|e| Failure(3, format!("{}: {}", e.class, e.message)));
        }
        match format {
            "%D" => Err(Failure(
                3,
                "java.util.UnknownFormatConversionException: Conversion = 'D'".into(),
            )),
            "%B" | "%C" | "%S" => Ok(self.javaText().to_uppercase()),
            _ => Ok(self.javaText().into_owned()),
        }
    }

    // Preserve the boxed value separately from the printed text only when
    // necessary. In particular the printed decimal may already be rounded.
    fn retained(self, text: &str) -> Option<Cell<'static>> {
        Some(match self {
            Self::String(s) if s == text => return None,
            Self::String(s) => Cell::String(Cow::Owned(s.into_owned())),
            Self::Byte(n) => Cell::Byte(n),
            Self::Short(n) => Cell::Short(n),
            Self::Integer(n) => Cell::Integer(n),
            Self::Long(n) => Cell::Long(n),
            Self::Float(n) => Cell::Float(n),
            Self::Double(n) => Cell::Double(n),
            Self::Boolean(b) => Cell::Boolean(b),
            Self::Character(c) => Cell::Character(c),
            Self::Null => Cell::Null,
        })
    }
}

// Report layouts use the same few precision patterns across all rows.
// Cache only fixed, bounded patterns. User-provided formats stay local.
fn decimal(format: &str, value: f64) -> Result<String, FormatError> {
    type Cached = OnceLock<Result<DoubleFormat<'static>, FormatError>>;
    static TWO: Cached = OnceLock::new();
    static FOUR: Cached = OnceLock::new();
    static EIGHT: Cached = OnceLock::new();
    let formatter = match format {
        "%.2f" => TWO.get_or_init(|| DoubleFormat::parse("%.2f")),
        "%.4f" => FOUR.get_or_init(|| DoubleFormat::parse("%.4f")),
        "%.8f" => EIGHT.get_or_init(|| DoubleFormat::parse("%.8f")),
        _ => return DoubleFormat::parse(format)?.format(value),
    };
    formatter.as_ref().map_err(Clone::clone)?.format(value)
}

fn compareDouble(a: f64, b: f64) -> Ordering {
    if a.is_nan() || b.is_nan() {
        a.is_nan().cmp(&b.is_nan())
    } else {
        a.total_cmp(&b)
    }
}

fn ROW_COMPARATOR(a: &DataRow, b: &DataRow, types: &[Type]) -> HtsResult<Ordering> {
    use Cell::*;
    for (col, &ty) in types.iter().take(a.text.len()).enumerate() {
        let x = &a.value(col, ty)?;
        let y = &b.value(col, ty)?;
        let result = match (x, y) {
            (Null, _) | (_, Null) => {
                return Err(Failure(3, "java.lang.NullPointerException".into()))
            }
            (Byte(x), Byte(y)) => x.cmp(y),
            (Short(x), Short(y)) => x.cmp(y),
            (Integer(x), Integer(y)) => x.cmp(y),
            (Long(x), Long(y)) => x.cmp(y),
            (Float(x), Float(y)) => compareDouble(f64::from(*x), f64::from(*y)),
            (Double(x), Double(y)) => compareDouble(*x, *y),
            (Character(x), Character(y)) => x.cmp(y),
            _ => x.javaText().encode_utf16().cmp(y.javaText().encode_utf16()),
        };
        if result != Ordering::Equal {
            return Ok(result);
        }
    }
    Ok(Ordering::Equal)
}

#[derive(Clone, Eq, Hash, PartialEq)]
pub(crate) enum RowId {
    Integer(i32),
    Long(i64),
    String(String),
}
impl RowId {
    fn asCell(&self) -> Cell<'_> {
        match self {
            Self::Integer(n) => Cell::Integer(*n),
            Self::Long(n) => Cell::Long(*n),
            Self::String(s) => Cell::String(Cow::Borrowed(s)),
        }
    }
}

#[derive(Default)]
struct DataRow {
    text: Vec<String>,
    // None for the ordinary read/print path, where the type is defined by
    // the column. An uninitialized cell is distinct from the string "null".
    cells: Option<Box<[Option<Cell<'static>>]>>,
}

impl DataRow {
    fn rendered<'s>(&'s self, i: usize, text: &'s str) -> &'s str {
        if text.is_empty() && matches!(self.original(i), Some(Cell::Null)) {
            "null"
        } else {
            text
        }
    }

    fn original(&self, col: usize) -> Option<&Cell<'static>> {
        self.cells.as_ref()?.get(col)?.as_ref()
    }

    fn value(&self, col: usize, ty: Type) -> HtsResult<Cell<'_>> {
        match self.original(col) {
            Some(Cell::String(s)) => Ok(Cell::String(Cow::Borrowed(s))),
            Some(c) => Ok(c.clone()),
            None => Ok(ty
                .Parse(
                    self.text
                        .get(col)
                        .ok_or_else(|| array_bounds(col, self.text.len()))?,
                )?
                .into()),
        }
    }
}

pub(crate) struct GATKReportTable {
    pub(crate) name: String,
    description: String,
    sortingWay: Sorting,
    formats: Vec<String>,
    types: Vec<Type>,
    columns: Vec<String>,
    columnFormats: Option<Vec<GATKReportColumnFormat>>,
    fixed: OnceLock<Vec<GATKReportColumnFormat>>,
    rows: Vec<DataRow>,
    // File rows and index-only tables have identity mappings. Materialize
    // the map only when a caller supplies its own IDs.
    rowIdToIndex: Option<HashMap<RowId, i32>>,
    // Java sorts the underlying array in place, visible to later getters.
    // A permutation keeps the shared write(&self, ...) API and row borrows.
    columnOrder: OnceLock<Vec<usize>>,
}

fn exception(msg: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {msg}"),
    )
}

fn array_bounds(index: usize, len: usize) -> Failure {
    Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"))
}

fn missing_index() -> Failure {
    Failure(3, "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null".into())
}

pub(crate) fn count(value: Option<&str>) -> HtsResult<usize> {
    value
        .and_then(|v| parseInt(&JStr::from(v)).ok())
        .and_then(|n| n.try_into().ok())
        .ok_or_else(|| user("Invalid GATK report header."))
}

impl GATKReportTable {
    pub(crate) fn read<'a>(lines: &mut impl Iterator<Item = &'a str>) -> HtsResult<Self> {
        Self::readWithVersion(lines, GATKReportVersion::V1_1)
    }

    pub(crate) fn readWithVersion<'a>(
        lines: &mut impl Iterator<Item = &'a str>,
        version: GATKReportVersion,
    ) -> HtsResult<Self> {
        if !matches!(version, GATKReportVersion::V1_1) {
            return Err(exception(
                "We no longer support older versions of the GATK Tables",
            ));
        }
        let mut next = || {
            lines
                .next()
                .ok_or_else(|| user("Unexpected end of GATK report."))
        };
        // String.split(":") discards trailing empty fields, not interior ones.
        let fields = |line: &'a str| {
            let mut parts: Vec<_> = line.split(':').collect();
            if !line.is_empty() {
                while parts.last() == Some(&"") {
                    parts.pop();
                }
            }
            parts
        };
        let layout = fields(next()?);
        let label = fields(next()?);
        let name = label
            .get(TableNameHeaderFields::NAME.index())
            .ok_or_else(|| array_bounds(TableNameHeaderFields::NAME.index(), label.len()))?;
        let description = label
            .get(TableNameHeaderFields::DESCRIPTION.index())
            .copied()
            .unwrap_or_default();
        let field = |i: usize| {
            layout
                .get(i)
                .copied()
                .ok_or_else(|| array_bounds(i, layout.len()))
        };
        let number = |key: TableDataHeaderFields| {
            parseInt(&JStr::from(field(key.index())?)).map_err(|e| Failure(3, e.to_string()))
        };
        let capacity = |n: i32| {
            usize::try_from(n).map_err(|_| {
                Failure(
                    3,
                    format!("java.lang.IllegalArgumentException: Illegal Capacity: {n}"),
                )
            })
        };
        let width = number(TableDataHeaderFields::COLS)?;
        let n = capacity(number(TableDataHeaderFields::ROWS)?)?;
        let width = capacity(width)?;
        let header = JStr::from(next()?);
        let starts = getWordStarts(&header);
        let names = splitFixedWidth(&header, &starts)?;
        // Do not allocate based only on an untrusted declared width.
        let mut table = Self::empty(
            name,
            description,
            width.min(names.len()),
            Sorting::DO_NOT_SORT,
        );
        let name_count = names.len();
        let mut names = names.into_iter();
        for i in 0..width {
            let format = field(TableDataHeaderFields::FORMAT_START.index() + i)?;
            let column = names.next().ok_or_else(|| array_bounds(i, name_count))?;
            table.pushColumn(column, format);
        }
        let mut checked = vec![false; width];
        for _ in 0..n {
            let mut values = splitFixedWidth(&JStr::from(next()?), &starts)?;
            values.truncate(width);
            // Java parses each fixed-width field before GATKReportColumn
            // formats it, even in columns ignored by downstream consumers.
            // String cells may legitimately contain embedded whitespace.
            for (i, text) in values.iter().enumerate() {
                let value = table.types[i].Parse(text)?;
                if !checked[i] && !matches!(value, Value::Decimal(n) if !n.is_finite()) {
                    DoubleFormat::parse(&table.formats[i])
                        .and_then(|pattern| match value {
                            Value::Decimal(_) => pattern.validate_double_argument(),
                            Value::String(_) => pattern.validate_string_argument(),
                            // The other types only have single, exact format
                            // tokens, all checked during parsing.
                            _ => Ok(()),
                        })
                        .map_err(|e| Failure(3, format!("{}: {}", e.class, e.message)))?;
                    checked[i] = true;
                }
            }
            table.addRow(values);
        }
        let _ = lines.next();
        Ok(table)
    }

    fn empty(name: &str, description: &str, width: usize, sortingWay: Sorting) -> Self {
        Self {
            name: name.into(),
            description: description.into(),
            sortingWay,
            columns: Vec::with_capacity(width),
            formats: Vec::with_capacity(width),
            types: Vec::with_capacity(width),
            columnFormats: None,
            fixed: OnceLock::new(),
            rows: Vec::new(),
            rowIdToIndex: None,
            columnOrder: OnceLock::new(),
        }
    }

    /// Existing callers supply preformatted columns and their own row order.
    pub(crate) fn new(name: &str, description: &str, columns: &[(&str, &str)]) -> Self {
        let mut table = Self::empty(name, description, columns.len(), Sorting::DO_NOT_SORT);
        for &(column, format) in columns {
            table.addColumn(column, format);
        }
        table
    }

    pub(crate) fn withCapacity(name: &str, description: &str, numColumns: i32) -> HtsResult<Self> {
        Self::withSorting(name, description, numColumns, Sorting::SORT_BY_ROW)
    }

    pub(crate) fn withSorting(
        name: &str,
        description: &str,
        numColumns: i32,
        sortingWay: Sorting,
    ) -> HtsResult<Self> {
        if !Self::isValidName(name) {
            return Err(exception(format!("Attempted to set a GATKReportTable name of '{name}'.  GATKReportTable names must be purely alphanumeric - no spaces or special characters are allowed.")));
        }
        if !Self::isValidDescription(description) {
            return Err(exception(format!("Attempted to set a GATKReportTable description of '{description}'.  GATKReportTable descriptions must not contain newlines.")));
        }
        if numColumns < 0 {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: Illegal Capacity: {numColumns}"),
            ));
        }
        Ok(Self::empty(
            name,
            description,
            numColumns as usize,
            sortingWay,
        ))
    }

    fn isValidName(name: &str) -> bool {
        name.bytes()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-' | b'.'))
    }

    fn isValidDescription(description: &str) -> bool {
        !description.contains(['\r', '\n'])
    }

    fn ids(&mut self) -> &mut HashMap<RowId, i32> {
        self.rowIdToIndex.get_or_insert_with(|| {
            (0..self.rows.len() as i32)
                .map(|n| (RowId::Integer(n), n))
                .collect()
        })
    }

    fn indexOf(&self, id: &RowId) -> Option<i32> {
        match (&self.rowIdToIndex, id) {
            (Some(map), _) => map.get(id).copied(),
            (None, RowId::Integer(n)) if (*n as usize) < self.rows.len() => Some(*n),
            _ => None,
        }
    }

    pub(crate) fn addRowID(&mut self, id: &str, populateFirstColumn: bool) -> HtsResult<()> {
        self.addRowIDMappingWithValue(
            RowId::String(id.into()),
            self.getNumRows() as i32,
            populateFirstColumn,
        )
    }

    pub(crate) fn addRowIDMapping(&mut self, id: &str, index: i32) -> HtsResult<()> {
        self.addRowIDMappingWithValue(RowId::String(id.into()), index, false)
    }

    pub(crate) fn addRowIDMappingWithValue(
        &mut self,
        id: RowId,
        index: i32,
        populateFirstColumn: bool,
    ) -> HtsResult<()> {
        self.expandTo(index, false);
        if populateFirstColumn {
            self.ids().insert(id.clone(), index);
            self.set(index, 0, id.asCell())
        } else {
            self.ids().insert(id, index);
            Ok(())
        }
    }

    pub(crate) fn addColumn(&mut self, columnName: &str, format: &str) {
        self.pushColumn(columnName.into(), format);
    }

    fn pushColumn(&mut self, name: String, format: &str) {
        let ty = Type::fromFormatString(format);
        for formats in self.columnFormats.iter_mut().chain(self.fixed.get_mut()) {
            formats.push(GATKReportColumn::new(&name, format, ty).columnFormat);
        }
        self.columns.push(name);
        self.formats.push(format.into());
        self.types.push(ty);
    }

    fn verifyEntry(&self, rowIndex: i32, colIndex: i32) -> HtsResult<()> {
        if rowIndex < 0 || colIndex as usize >= self.getNumColumns() {
            return Err(exception(format!(
                "attempted to access a cell that does not exist in table '{}'",
                self.name
            )));
        }
        Ok(())
    }

    fn materializeOrder(&mut self) {
        if let Some(order) = self.columnOrder.take() {
            self.rows = order
                .into_iter()
                .map(|i| std::mem::take(&mut self.rows[i]))
                .collect();
        }
    }

    fn expandTo(&mut self, rowIndex: i32, updateRowIdMap: bool) {
        if rowIndex < self.rows.len() as i32 {
            return;
        }
        self.materializeOrder();
        if !updateRowIdMap {
            self.ids();
        }
        let n = self.getNumColumns();
        while self.rows.len() <= rowIndex as usize {
            if let (true, Some(map)) = (updateRowIdMap, &mut self.rowIdToIndex) {
                let i = self.rows.len() as i32;
                map.insert(RowId::Integer(i), i);
            }
            self.rows.push(DataRow {
                text: vec![String::new(); n],
                cells: Some(vec![Some(Cell::Null); n].into_boxed_slice()),
            });
        }
    }

    fn rowForId(&mut self, id: RowId) -> (i32, bool) {
        if let Some(index) = self.indexOf(&id) {
            return (index, false);
        }
        let index = self.getNumRows() as i32;
        self.ids().insert(id, index);
        self.expandTo(index, false);
        (index, true)
    }

    fn columnIndex(&self, name: &str) -> HtsResult<i32> {
        self.columns
            .iter()
            .rposition(|s| s == name)
            .map(|i| i as i32)
            .ok_or_else(missing_index)
    }

    pub(crate) fn setById(
        &mut self,
        id: RowId,
        columnName: &str,
        value: Cell<'_>,
    ) -> HtsResult<()> {
        let (index, _) = self.rowForId(id);
        self.set(index, self.columnIndex(columnName)?, value)
    }

    pub(crate) fn set(&mut self, rowIndex: i32, colIndex: i32, value: Cell<'_>) -> HtsResult<()> {
        self.expandTo(rowIndex, true);
        self.verifyEntry(rowIndex, colIndex)?;
        let i = colIndex as usize;
        let ty = self.types[i];
        let value = match value {
            Cell::Null => Cell::String(Cow::Borrowed("null")),
            value => Self::fixType(value, ty),
        };
        let actual = Type::fromObject(value.asValue().unwrap());
        if ty != Type::Unknown && ty != actual {
            return Err(exception(format!(
                "Tried to add an object of type: {actual:?} to a column of type: {ty:?}"
            )));
        }
        self.materializeOrder();
        self.prepareFormatting();
        let row = &mut self.rows[rowIndex as usize];
        let n = row.text.len();
        if i >= n {
            return Err(array_bounds(i, n));
        }
        let text = value.formatted(ty, &self.formats[i])?;
        row.cells
            .get_or_insert_with(|| vec![None; n].into_boxed_slice())[i] = value.retained(&text);
        if self.fixed.get().is_none() {
            if let Some(columns) = self.columnFormats.as_mut() {
                GATKReportColumn::updateFormatted(&mut columns[i], &text, &self.formats[i]);
            }
        }
        row.text[i] = text;
        Ok(())
    }

    pub(crate) fn increment(&mut self, id: RowId, columnName: &str) -> HtsResult<()> {
        let (index, created) = self.rowForId(id);
        let col = self.columnIndex(columnName)?;
        let prev = if created {
            0
        } else if let Cell::Integer(v) = self.get(index, col)? {
            v
        } else {
            return Err(exception(
                "Attempting to increment a value in a cell that is not an integer",
            ));
        };
        self.set(index, col, Cell::Integer(prev.wrapping_add(1)))
    }

    fn fixType(value: Cell<'_>, ty: Type) -> Cell<'_> {
        if let Cell::String(ref s) = value {
            if matches!(ty, Type::Integer | Type::Decimal)
                || (ty == Type::Character && s.encode_utf16().count() == 1)
            {
                if let Ok(parsed) = ty.Parse(s) {
                    match parsed {
                        Value::Decimal(v) => return Cell::Double(v),
                        Value::Integer(v) => return Cell::Long(v),
                        Value::Character(c) => return Cell::Character(c),
                        _ => {}
                    }
                }
            }
        }
        value
    }

    pub(crate) fn getById(&self, id: &RowId, columnName: &str) -> HtsResult<Cell<'_>> {
        self.getByColumn(self.indexOf(id).ok_or_else(missing_index)?, columnName)
    }

    fn physicalIndex(&self, row: usize) -> usize {
        self.columnOrder.get().map_or(row, |order| order[row])
    }

    pub(crate) fn getRow(&self, rowIndex: i32) -> HtsResult<Row<'_>> {
        if rowIndex as usize >= self.rows.len() {
            return Err(Failure(3, format!("java.lang.IndexOutOfBoundsException: Index {rowIndex} out of bounds for length {}", self.rows.len())));
        }
        Ok(Row {
            columns: &self.columns,
            types: &self.types,
            data: &self.rows[self.physicalIndex(rowIndex as usize)],
        })
    }

    pub(crate) fn getByColumn(&self, rowIndex: i32, columnName: &str) -> HtsResult<Cell<'_>> {
        self.get(rowIndex, self.columnIndex(columnName)?)
    }

    pub(crate) fn get(&self, rowIndex: i32, columnIndex: i32) -> HtsResult<Cell<'_>> {
        self.verifyEntry(rowIndex, columnIndex)?;
        self.getRow(rowIndex)?
            .data
            .value(columnIndex as usize, self.types[columnIndex as usize])
    }

    /// The native callers pass cells already formatted by the producing tool.
    pub(crate) fn addRow(&mut self, values: Vec<String>) {
        debug_assert_eq!(values.len(), self.columns.len());
        self.materializeOrder();
        if let Some(ids) = &mut self.rowIdToIndex {
            let index = self.rows.len() as i32;
            ids.insert(RowId::Integer(index), index);
        }
        if let Some(columns) = self
            .columnFormats
            .as_mut()
            .filter(|_| self.fixed.get().is_none())
        {
            for ((column, format), value) in columns.iter_mut().zip(&self.formats).zip(&values) {
                GATKReportColumn::updateFormatted(column, value, format);
            }
        }
        self.rows.push(DataRow {
            text: values,
            cells: None,
        });
    }

    // Reading a report should not compute layout unless the table is
    // printed or edited. Capture widths before replacements and concatenation.
    fn initialFormatting(&self) -> Vec<GATKReportColumnFormat> {
        let mut columns = self
            .columns
            .iter()
            .enumerate()
            .map(|(i, name)| {
                GATKReportColumn::new(name, &self.formats[i], self.types[i]).columnFormat
            })
            .collect::<Vec<_>>();
        for row in &self.rows {
            for ((column, value), format) in columns.iter_mut().zip(&row.text).zip(&self.formats) {
                GATKReportColumn::updateFormatted(column, value, format);
            }
        }
        columns
    }

    fn prepareFormatting(&mut self) {
        if self.fixed.get().is_none() && self.columnFormats.is_none() {
            self.columnFormats = Some(self.initialFormatting());
        }
    }

    fn layout(&self) -> &[GATKReportColumnFormat] {
        self.fixed.get_or_init(|| match &self.columnFormats {
            None => self.initialFormatting(),
            Some(columns) => columns.clone(),
        })
    }

    pub(crate) fn write(&self, out: &mut impl Write) -> io::Result<()> {
        self.writeWithSorting(out, self.sortingWay)
    }

    pub(crate) fn writeWithSorting(
        &self,
        out: &mut impl Write,
        sortingWay: Sorting,
    ) -> io::Result<()> {
        write!(
            out,
            "#:GATKTable:{}:{}",
            self.getNumColumns(),
            self.getNumRows()
        )?;
        for i in 0..self.columns.len() {
            write!(out, ":{}", self.format(i))?;
        }
        writeln!(out, ":;")?;
        writeln!(out, "#:GATKTable:{}:{}", self.name, self.description)?;
        let columns = self.layout();
        for (i, (column, name)) in columns.iter().zip(&self.columns).enumerate() {
            if i != 0 {
                out.write_all(b"  ")?;
            }
            column.writeName(out, name)?;
        }
        writeln!(out)?;
        if sortingWay == Sorting::SORT_BY_ROW
            && self
                .rowIdToIndex
                .as_ref()
                .is_some_and(|m| m.len() != self.rows.len())
        {
            return Err(io::Error::other(exception("There isn't a 1-to-1 mapping from row ID to index; this can happen when rows are not created consistently")));
        }
        if let Some(order) = self
            .getOrderedRows(sortingWay, true)
            .map_err(io::Error::other)?
        {
            for i in order {
                let data = self.getRow(i).map_err(io::Error::other)?.data;
                Self::writeRow(out, data, columns)?;
            }
        } else {
            for row in self.rows() {
                Self::writeRow(out, row.data, columns)?;
            }
        }
        writeln!(out)
    }

    fn writeRow(
        out: &mut impl Write,
        row: &DataRow,
        columns: &[GATKReportColumnFormat],
    ) -> io::Result<()> {
        for (i, (column, value)) in columns.iter().zip(&row.text).enumerate() {
            if i != 0 {
                out.write_all(b"  ")?;
            }
            column.writeValue(out, row.rendered(i, value))?;
        }
        writeln!(out)
    }

    pub(crate) fn getNumRows(&self) -> usize {
        self.rows.len()
    }

    pub(crate) fn getNumColumns(&self) -> usize {
        self.columns.len()
    }

    pub(crate) fn getColumnInfo(&self) -> &[String] {
        &self.columns
    }

    fn format(&self, i: usize) -> &str {
        if self.types[i] == Type::Unknown {
            "%s"
        } else {
            &self.formats[i]
        }
    }

    pub(crate) fn columnInfo(&self) -> impl ExactSizeIterator<Item = GATKReportColumn<'_>> {
        self.columns.iter().enumerate().map(|(i, name)| {
            let mut c = GATKReportColumn::new(name, &self.formats[i], self.types[i]);
            c.columnFormat = self.layout()[i];
            c
        })
    }

    pub(crate) fn getTableName(&self) -> &str {
        &self.name
    }

    pub(crate) fn getTableDescription(&self) -> &str {
        &self.description
    }

    pub(crate) fn rows(&self) -> impl Iterator<Item = Row<'_>> {
        (0..self.rows.len()).map(|i| Row {
            columns: &self.columns,
            types: &self.types,
            data: &self.rows[self.physicalIndex(i)],
        })
    }

    /// Move the source rows without copying their strings. GATK computes the
    /// offset after appending, even when resulting ID mappings are out of range.
    pub(crate) fn concat(&mut self, mut table: Self) -> HtsResult<()> {
        if !self.isSameFormat(&table) {
            return Err(exception(
                "Error trying to concatenate tables with different formats",
            ));
        }
        self.materializeOrder();
        table.materializeOrder();
        self.prepareFormatting();
        self.ids();
        let sourceSize = table.getNumRows() as i32;
        self.rows.append(&mut table.rows);
        let offset = self.getNumRows() as i32;
        let ids = self.ids();
        if let Some(other) = table.rowIdToIndex {
            ids.extend(
                other
                    .into_iter()
                    .map(|(id, i)| (id, i.wrapping_add(offset))),
            );
        } else {
            ids.extend((0..sourceSize).map(|i| (RowId::Integer(i), i.wrapping_add(offset))));
        }
        Ok(())
    }

    pub(crate) fn isSameFormat(&self, table: &Self) -> bool {
        self.name == table.name
            && self.description == table.description
            && self.columns == table.columns
            && (0..self.columns.len()).all(|i| self.format(i) == table.format(i))
    }

    pub(crate) fn equals(&self, table: &Self) -> HtsResult<bool> {
        if !self.isSameFormat(table) || self.getNumRows() != table.getNumRows() {
            return Ok(false);
        }
        let left = self.getOrderedRows(self.sortingWay, false)?;
        let right = table.getOrderedRows(table.sortingWay, false)?;
        let ordered = |rows: &Option<Vec<i32>>, i: usize| -> HtsResult<i32> {
            match rows {
                None => Ok(i as i32),
                Some(order) => order.get(i).copied().ok_or_else(|| {
                    Failure(3, format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", order.len()))
                }),
            }
        };
        for i in 0..self.rows.len() {
            let a = self.getRow(ordered(&left, i)?)?;
            let b = table.getRow(ordered(&right, i)?)?;
            for col in 0..a.data.text.len() {
                let x = a.data.value(col, self.types[col])?;
                let y = b.data.value(col, table.types[col])?;
                if matches!(x, Cell::Null) || matches!(y, Cell::Null) {
                    return Err(Failure(3, "java.lang.NullPointerException".into()));
                }
                if x.javaText() != y.javaText() {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Column sorting is observable through subsequent indexed reads. Sorting
    /// by ID instead produces a temporary order and leaves storage untouched.
    fn getOrderedRows(&self, sortingWay: Sorting, writing: bool) -> HtsResult<Option<Vec<i32>>> {
        match sortingWay {
            Sorting::DO_NOT_SORT => Ok(None),
            Sorting::SORT_BY_COLUMN => {
                if self.columnOrder.get().is_none() && self.rows.len() > 1 {
                    let mut order = (0..self.rows.len()).collect::<Vec<_>>();
                    let mut error = None;
                    order.sort_by(|&a, &b| {
                        ROW_COMPARATOR(&self.rows[a], &self.rows[b], &self.types).unwrap_or_else(
                            |e| {
                                error = Some(e);
                                Ordering::Equal
                            },
                        )
                    });
                    if let Some(e) = error {
                        return Err(e);
                    }
                    let _ = self.columnOrder.set(order);
                }
                Ok(None)
            }
            Sorting::SORT_BY_ROW => {
                let Some(map) = &self.rowIdToIndex else {
                    return Ok(None);
                };
                let mut ordered = map.iter().collect::<Vec<_>>();
                if let Some(&(id, _)) = ordered.first() {
                    if ordered
                        .iter()
                        .any(|&(key, _)| std::mem::discriminant(id) != std::mem::discriminant(key))
                    {
                        if writing {
                            return Err(exception("Unable to sort the rows based on the row IDs because the ID Objects are of different types"));
                        }
                        return Ok(None);
                    }
                }
                ordered.sort_unstable_by(|(a, _), (b, _)| match (a, b) {
                    (RowId::Integer(a), RowId::Integer(b)) => a.cmp(b),
                    (RowId::Long(a), RowId::Long(b)) => a.cmp(b),
                    (RowId::String(a), RowId::String(b)) => a.encode_utf16().cmp(b.encode_utf16()),
                    _ => unreachable!(),
                });
                Ok(Some(ordered.into_iter().map(|(_, i)| *i).collect()))
            }
        }
    }
}

pub(crate) struct Row<'a> {
    columns: &'a [String],
    types: &'a [Type],
    data: &'a DataRow,
}
impl<'a> Row<'a> {
    fn columnIndex(&self, name: &str) -> HtsResult<usize> {
        self.columns
            .iter()
            .rposition(|s| s == name)
            .ok_or_else(|| user(format!("Missing column: {name}")))
    }
    pub(crate) fn get(&self, name: &str) -> HtsResult<&'a str> {
        let col = self.columnIndex(name)?;
        self.data
            .text
            .get(col)
            .map(|s| self.data.rendered(col, s))
            .ok_or_else(|| array_bounds(col, self.data.text.len()))
    }

    pub(crate) fn getObject(&self, name: &str) -> HtsResult<Value<'a>> {
        let i = self.columnIndex(name)?;
        if let Some(cell) = self.data.original(i) {
            return cell
                .asValue()
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()));
        }
        let ty = self
            .types
            .get(i)
            .ok_or_else(|| user("Missing GATK column format"))?;
        ty.Parse(
            self.data
                .text
                .get(i)
                .ok_or_else(|| array_bounds(i, self.data.text.len()))?,
        )
    }
}
