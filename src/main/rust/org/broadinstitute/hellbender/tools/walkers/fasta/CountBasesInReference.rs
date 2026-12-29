//! CountBasesInReference.apply and onTraversalSuccess.

#[path = "CountBasesInReference/native.rs"]
mod jvm_free;
pub use jvm_free::{run, run_cli, run_os};

#[allow(non_snake_case)]
struct CountBasesInReference<'a> {
    baseCounts: [i64; 256],
    output: crate::optional_text_output_argument_collection::OptionalTextOutputArgumentCollection<'a>,
}

impl CountBasesInReference<'_> {
    fn apply(&mut self, bases: &[u8]) -> crate::failure::HtsResult<()> {
        for &base in bases {
            if base > 127 {
                return Err(crate::failure::Failure(
                    3,
                    "reference base exceeds signed array index".into(),
                ));
            }
            let n = &mut self.baseCounts[usize::from(base)];
            *n = n.wrapping_add(1);
        }
        Ok(())
    }

    fn counts_text(&self) -> String {
        use std::fmt::Write;
        let mut text = String::new();
        for (i, &n) in self.baseCounts.iter().enumerate() {
            if n > 0 {
                writeln!(text, "{} : {n}", char::from(i as u8)).expect("writing to String");
            }
        }
        text
    }
}
