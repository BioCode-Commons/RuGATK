//! Keep Java's SORT_BY_ROW order on concatenated stratifier keys.
use super::*;
use crate::{gatk_report::GATKReport, gatk_report_table::GATKReportTable};
pub(super) fn writeReport(
    path: &Path,
    options: &VariantEvalArgumentCollection,
    manager: &manager::StratificationManager,
    processed: i64,
) -> HtsResult<()> {
    let mut order = (0..manager.contexts.len())
        .map(|k| (manager.getStratsAndStatesStringForKey(k), k))
        .collect::<Vec<_>>();
    order.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
    // Fixed-width histogram counters preserve order within a key. Appending
    // them can change the order across keys only for overlapping prefixes.
    let overlapping = order
        .windows(2)
        .any(|pair| pair[1].0.starts_with(&pair[0].0));
    let mut tables = Vec::with_capacity(options.modules.len());
    for &module in &options.modules {
        let scanner = analysis_module_scanner::AnalysisModuleScanner::scan(module)?;
        let mut columns = vec![(module.name(), "%s")];
        columns.extend(options.strata.iter().map(|s| (s.name(), s.getFormat())));
        if let Some(map) = scanner.getMoltenAnnotation() {
            columns.extend(map.columns());
        } else {
            columns.extend(scanner.getData().iter().map(data_point::DataPoint::column));
        }
        let mut table =
            GATKReportTable::new(module.name(), scanner.getAnalysis().description, &columns);
        let mut molten = Vec::new();
        for (prefix, key) in &order {
            let key = *key;
            let mut row = Vec::with_capacity(columns.len());
            row.push(module.name().to_string());
            row.extend(manager.getStratsAndStatesForKey(key));
            if scanner.hasMoltenField() {
                for (counter, values) in manager.contexts[key]
                    .histogram
                    .finalizeEvaluation()
                    .enumerate()
                {
                    let mut cells = Vec::with_capacity(columns.len());
                    cells.extend(row.iter().cloned());
                    cells.extend(values);
                    if overlapping {
                        molten.push((format!("{prefix}{counter:05}"), cells));
                    } else {
                        table.addRow(cells);
                    }
                }
                continue;
            }
            row.extend(manager.contexts[key].finalizeEvaluation(
                module,
                processed,
                &options.samples,
            )?);
            table.addRow(row);
        }
        molten.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        for (_, row) in molten {
            table.addRow(row);
        }
        tables.push(table);
    }
    let report = GATKReport::fromTables(tables);
    crate::io_utils::makePrintStreamMaybeGzipped(path, |out| report.print(out)).map_err(user)
}
/// The non-negative rate columns use String.format("%.2e", value).
pub(super) fn scientific(value: f64) -> String {
    if value == 0.0 {
        return "0.00e+00".into();
    }
    let text = rupicard_jdk::java::lang::double::toString(value);
    let (mantissa, scale) = text.split_once('E').map_or((text.as_str(), 0), |(s, e)| {
        (s, e.parse::<i32>().expect("JDK exponent"))
    });
    let mut exp = scale + mantissa.find('.').unwrap_or(mantissa.len()) as i32 - 1;
    let mut digits = mantissa.bytes().filter(|&d| d != b'.').peekable();
    while digits.peek() == Some(&b'0') {
        exp -= 1;
        digits.next();
    }
    let mut coefficient = 0u32;
    for _ in 0..3 {
        coefficient = 10 * coefficient + u32::from(digits.next().unwrap_or(b'0') - b'0');
    }
    if digits.next().is_some_and(|v| v >= b'5') {
        coefficient += 1;
    }
    if coefficient == 1000 {
        coefficient = 100;
        exp += 1;
    }
    format!("{}.{:02}e{exp:+03}", coefficient / 100, coefficient % 100)
}
