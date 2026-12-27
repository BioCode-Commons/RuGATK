//! Delimited single-key tables. Preserve file order for columns, keep the
//! final row for duplicate keys, and supply a blank row for absent keys.
use super::{
    metadata::FuncotationMetadata,
    metadata_utils::createWithUnknownAttributes,
    table::{Format, TableFuncotation},
    unsupported, user, HtsResult,
};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufRead, BufReader},
    path::PathBuf,
};

pub(in crate::funcotate_segments) struct Config {
    pub name: String,
    pub version: String,
    pub file: PathBuf,
    pub key_column: usize,
    pub delimiter: char,
    pub permissive: bool,
}

pub(in crate::funcotate_segments) struct SimpleKeyXsvFuncotationFactory {
    info: String,
    columns: Vec<String>,
    annotation_map: HashMap<String, TableFuncotation>,
    empty: TableFuncotation,
    format: Format,
}

fn split(raw: &str, sep: char) -> Vec<&str> {
    let mut fields: Vec<_> = raw.split(sep).collect();
    if !raw.is_empty() {
        while fields.last() == Some(&"") {
            fields.pop();
        }
    }
    fields
}

impl SimpleKeyXsvFuncotationFactory {
    pub(in crate::funcotate_segments) fn new(
        config: Config,
        overrides: &BTreeMap<String, String>,
        excluded: &HashSet<&str>,
        format: Format,
    ) -> HtsResult<Self> {
        let mut lines = BufReader::new(File::open(&config.file).map_err(user)?).lines();
        let header = lines
            .next()
            .ok_or_else(|| unsupported("missing XSV header"))?
            .map_err(user)?;
        let columns = Self::createColumnNames(&config, &header)?;
        let empty = TableFuncotation::create(
            &columns,
            &vec![""; columns.len()],
            overrides,
            excluded,
            format,
        );
        let mut factory = Self {
            info: format!("{} {}", config.name, config.version),
            columns,
            empty,
            format,
            annotation_map: HashMap::new(),
        };
        factory.populateAnnotationMap(&config, lines, overrides, excluded)?;
        Ok(factory)
    }

    fn createColumnNames(config: &Config, header: &str) -> HtsResult<Vec<String>> {
        let mut names = split(header, config.delimiter);
        if names.len() < 2 || config.key_column >= names.len() {
            return Err(unsupported("invalid XSV header or key column"));
        }
        names.remove(config.key_column);
        let mut columns = Vec::with_capacity(names.len());
        for raw in names {
            let key = raw
                .trim_matches(|c: char| c.is_ascii_whitespace() || c == '\u{000b}')
                .replace(' ', "_");
            let name = format!("{}_{key}", config.name);
            columns.push(name);
        }
        let metadata = createWithUnknownAttributes(&columns)?;
        if metadata.retrieveAllHeaderInfo().len() != columns.len() {
            return Err(unsupported("duplicate XSV columns"));
        }
        Ok(columns)
    }

    fn populateAnnotationMap(
        &mut self,
        config: &Config,
        rows: impl Iterator<Item = std::io::Result<String>>,
        overrides: &BTreeMap<String, String>,
        excluded: &HashSet<&str>,
    ) -> HtsResult<()> {
        let mut empty_line = false;
        for row in rows {
            let row = row.map_err(user)?;
            if empty_line {
                return Err(unsupported("non-final empty XSV line"));
            }
            if row.is_empty() {
                empty_line = true;
                continue;
            }
            let mut values = split(&row, config.delimiter);
            if config.key_column >= values.len() {
                return Err(unsupported("missing XSV key"));
            }
            let key = values.remove(config.key_column);
            if values.len() != self.columns.len() {
                if !config.permissive || values.len() > self.columns.len() + 1 {
                    return Err(unsupported("unequal XSV column counts"));
                }
                values.resize(self.columns.len(), "");
            }
            let item =
                TableFuncotation::create(&self.columns, &values, overrides, excluded, self.format);
            self.annotation_map.insert(key.to_owned(), item);
        }
        Ok(())
    }

    pub(in crate::funcotate_segments) fn getInfoString(&self) -> &str {
        &self.info
    }
    pub(in crate::funcotate_segments) fn getSupportedFuncotationFields(&self) -> &[String] {
        &self.columns
    }

    /// For a GENE_NAME source the lookup is identical for all occurrences
    /// of the same transcript. FuncotationMap keeps one row per ALT.
    pub(in crate::funcotate_segments) fn createFuncotationsOnVariant(
        &self,
        gene: &str,
    ) -> &TableFuncotation {
        self.annotation_map.get(gene).unwrap_or(&self.empty)
    }
}
