//! Keep Java's SORT_BY_ROW order on concatenated stratifier keys.
use super::*;
use crate::{gatk_report::GATKReport, gatk_report_table::GATKReportTable};
use std::{
    fs::File,
    io::{BufWriter, Write},
};
pub(super) fn writeReport(
    path: &Path,
    options: &VariantEvalArgumentCollection,
    manager: &manager::StratificationManager,
    processed: i64,
) -> HtsResult<()> {
    if path
        .extension()
        .is_some_and(|s| s == "gz" || s == "bgz" || s == "bgzf")
    {
        return Err(Failure(
            69,
            "Compressed VariantEval reports are unavailable in this build.".into(),
        ));
    }
    let mut order = (0..manager.contexts.len())
        .map(|k| (manager.getStratsAndStatesStringForKey(k), k))
        .collect::<Vec<_>>();
    order.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
    let mut tables = Vec::new();
    for &module in &options.modules {
        let mut columns = vec![(module.name(), "%s")];
        columns.extend(options.strata.iter().map(|s| (s.name(), s.getFormat())));
        columns.extend_from_slice(module.fields());
        let mut table = GATKReportTable::new(module.name(), module.description(), &columns);
        let mut molten = Vec::new();
        for (prefix, key) in &order {
            let key = *key;
            let mut row = vec![module.name().to_string()];
            row.extend(manager.getStratsAndStatesForKey(key));
            if module == evaluator::Module::IndelLengthHistogram {
                for (counter, columns) in manager.contexts[key]
                    .histogram
                    .finalizeEvaluation()
                    .enumerate()
                {
                    let mut values = row.clone();
                    values.extend(columns);
                    molten.push((format!("{prefix}{counter:05}"), values));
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
    let mut out = BufWriter::new(File::create(path).map_err(user)?);
    GATKReport::fromTables(tables)
        .print(&mut out)
        .map_err(user)?;
    out.flush().map_err(user)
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
