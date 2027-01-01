use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use ruhtsjdk::htsjdk::samtools::SortOrder;
use rupicard_boundary::channel::{Fault, Transport};
const CLASS: &str = "picard.sam.SamFormatConverter";
#[derive(Clone, Copy, Debug, Default)]
pub struct SamFormatConverter;

#[allow(non_snake_case)]
impl SamFormatConverter {
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::convert(input, output, io, io.index)
    }
    pub fn convert(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        create_index: bool,
    ) -> NativeResult<()> {
        Self::convert_inner::<false>(input, output, io, create_index)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }
    #[doc(hidden)]
    pub fn doWorkWithNullLog(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::convert_inner::<true>(input, output, io, io.index)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }
    fn convert_inner<const NULL_LOG: bool>(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        create_index: bool,
    ) -> NativeResult<()> {
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        if NULL_LOG {
            hts::check_null_log_output(output)?;
        }
        let mut writer = io.writer(header, true, output)?;
        if create_index
            && writer
                .getFileHeader()
                .ok_or("Missing output header")?
                .getSortOrder()
                != SortOrder::coordinate
        {
            return Err("Can't CREATE_INDEX unless sort order is coordinate".into());
        }
        for record in reader.iterator()? {
            writer.addAlignment(record?)?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}
impl<T: Transport> Program<T> for SamFormatConverter {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;

        Self::doWork(&input, &output, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
