//! samx patch: records for minimal decoding (see `Reader::set_minimal_decoding`).

use std::io;

use noodles_sam::{self as sam, alignment::RecordBuf};

use super::container::{Container, slice::reader::skip};
use crate::Record;

/// A record buffer with the fields minimal decoding keeps.
pub(crate) fn record_buf(header: &sam::Header, record: &Record<'_>) -> io::Result<RecordBuf> {
    use sam::alignment::Record as _;

    let mut buf = RecordBuf::default();
    *buf.flags_mut() = record.flags()?;
    *buf.reference_sequence_id_mut() = record.reference_sequence_id(header).transpose()?;
    *buf.alignment_start_mut() = record.alignment_start().transpose()?;
    *buf.mapping_quality_mut() = record.mapping_quality().transpose()?;
    *buf.cigar_mut() = record.cigar().iter().collect::<io::Result<_>>()?;
    *buf.mate_reference_sequence_id_mut() =
        record.mate_reference_sequence_id(header).transpose()?;
    *buf.mate_alignment_start_mut() = record.mate_alignment_start().transpose()?;
    *buf.template_length_mut() = record.template_length()?;
    Ok(buf)
}

/// Decode every slice of `container` minimally, passing each record to `f` (which returns
/// `Ok(false)` to stop; the result is then `Ok(false)`).
pub(crate) fn for_each_record<F>(
    header: &sam::Header,
    container: &Container,
    mut f: F,
) -> io::Result<bool>
where
    F: FnMut(&Record<'_>) -> io::Result<bool>,
{
    let compression_header = container.compression_header()?;
    let (skip, blocks) = skip::minimal(&compression_header);

    for result in container.slices() {
        let slice = result?;
        let (core_data_src, external_data_srcs) = slice.decode_blocks_except(&blocks)?;
        let records = slice.records_with(
            None,
            header,
            &compression_header,
            &core_data_src,
            &external_data_srcs,
            skip,
        )?;

        for record in &records {
            if !f(&record)? {
                return Ok(false);
            }
        }
    }

    Ok(true)
}
