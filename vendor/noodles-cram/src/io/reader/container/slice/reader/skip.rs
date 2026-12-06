//! samx patch: "minimal" decoding, like htslib's `CRAM_OPT_REQUIRED_FIELDS` without
//! `SAM_QNAME | SAM_SEQ | SAM_QUAL | SAM_AUX`.
//!
//! Read names, bases, quality scores and tag values are not needed to count records by flag,
//! position, alignment span or mapping quality. Their external blocks are left compressed and
//! the series are not read, but only when that is safe: a series is skipped only if it reads no
//! bits from the core block and every external block it uses is used by skipped series alone
//! (series sharing a block are read in an interleaved order, so they must all be decoded).

use std::collections::HashSet;

use crate::container::{
    CompressionHeader, block,
    compression_header::{
        Encoding,
        encoding::codec::{Byte, ByteArray, Integer},
    },
};

/// Which series the record reader leaves unread.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Skip {
    /// RN
    pub names: bool,
    /// BA, BS, BB (and the bases of unmapped reads)
    pub bases: bool,
    /// QS, QQ
    pub quality_scores: bool,
    /// every tag value (TL is still read, unless `tag_sets`)
    pub tags: bool,
    /// core-only decoding: the features (FN, FC, FP, DL, RS, PD, HC, IN, SC), so no CIGAR (and
    /// the alignment span is the read length)
    pub features: bool,
    /// core-only decoding with the tag values skipped: TL is not read either
    pub tag_sets: bool,
}

/// External blocks a codec reads from, and whether it also reads core-block bits.
#[derive(Default)]
struct Usage {
    core: bool,
    blocks: Vec<block::ContentId>,
}

impl Usage {
    fn integer(codec: &Integer, u: &mut Usage) {
        match codec {
            Integer::External { block_content_id } => u.blocks.push(*block_content_id),
            Integer::Huffman { bit_lens, .. } => u.core |= bit_lens.iter().any(|&n| n > 0),
            Integer::Beta { len, .. } => u.core |= *len > 0,
            Integer::Golomb { .. }
            | Integer::Subexp { .. }
            | Integer::GolombRice { .. }
            | Integer::Gamma { .. } => u.core = true,
        }
    }

    fn byte(codec: &Byte, u: &mut Usage) {
        match codec {
            Byte::External { block_content_id } => u.blocks.push(*block_content_id),
            Byte::Huffman { bit_lens, .. } => u.core |= bit_lens.iter().any(|&n| n > 0),
        }
    }

    fn byte_array(codec: &ByteArray, u: &mut Usage) {
        match codec {
            ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            } => {
                Self::integer(len_encoding.get(), u);
                Self::byte(value_encoding.get(), u);
            }
            ByteArray::ByteArrayStop {
                block_content_id, ..
            } => u.blocks.push(*block_content_id),
        }
    }

    fn of_integer(e: Option<&Encoding<Integer>>) -> Usage {
        let mut u = Usage::default();
        if let Some(e) = e {
            Self::integer(e.get(), &mut u);
        }
        u
    }

    fn of_byte(e: Option<&Encoding<Byte>>) -> Usage {
        let mut u = Usage::default();
        if let Some(e) = e {
            Self::byte(e.get(), &mut u);
        }
        u
    }

    fn of_byte_array(e: Option<&Encoding<ByteArray>>) -> Usage {
        let mut u = Usage::default();
        if let Some(e) = e {
            Self::byte_array(e.get(), &mut u);
        }
        u
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Group {
    Required,
    Names,
    Bases,
    QualityScores,
    Tags,
    Features,
}

/// The series groups that can be skipped for minimal decoding, and the external blocks that then
/// need no decompression. With `core_only`, the features and the tag set ids are skippable too
/// (records then carry flags, reference ids, MAPQ and mate fields only).
pub fn minimal(
    compression_header: &CompressionHeader,
    core_only: bool,
) -> (Skip, HashSet<block::ContentId>) {
    let mut skipped = vec![
        Group::Names,
        Group::Bases,
        Group::QualityScores,
        Group::Tags,
    ];
    if core_only {
        skipped.push(Group::Features);
    }
    plan(compression_header, core_only, skipped)
}

/// samx patch: full decoding with the tag values left unread where that is safe (htslib's
/// `required_fields` without `SAM_AUX`, as `samtools fastq`/`fasta` set it), and the external
/// blocks that then need no decompression.
pub fn tags(compression_header: &CompressionHeader) -> (Skip, HashSet<block::ContentId>) {
    plan(compression_header, false, vec![Group::Tags])
}

/// The groups of `skipped` that can be left unread (see [`minimal`]).
fn plan(
    compression_header: &CompressionHeader,
    core_only: bool,
    mut skipped: Vec<Group>,
) -> (Skip, HashSet<block::ContentId>) {
    let e = compression_header.data_series_encodings();
    let (feat, tag_sets) = if core_only {
        (Group::Features, Group::Tags)
    } else {
        (Group::Required, Group::Required)
    };
    let mut series: Vec<(Group, Usage)> = vec![
        (Group::Required, Usage::of_integer(e.bam_flags())),
        (Group::Required, Usage::of_integer(e.cram_flags())),
        (
            Group::Required,
            Usage::of_integer(e.reference_sequence_ids()),
        ),
        (Group::Required, Usage::of_integer(e.read_lengths())),
        (Group::Required, Usage::of_integer(e.alignment_starts())),
        (Group::Required, Usage::of_integer(e.read_group_ids())),
        (Group::Names, Usage::of_byte_array(e.names())),
        (Group::Required, Usage::of_integer(e.mate_flags())),
        (
            Group::Required,
            Usage::of_integer(e.mate_reference_sequence_ids()),
        ),
        (
            Group::Required,
            Usage::of_integer(e.mate_alignment_starts()),
        ),
        (Group::Required, Usage::of_integer(e.template_lengths())),
        (Group::Required, Usage::of_integer(e.mate_distances())),
        (tag_sets, Usage::of_integer(e.tag_set_ids())),
        (feat, Usage::of_integer(e.feature_counts())),
        (feat, Usage::of_byte(e.feature_codes())),
        (feat, Usage::of_integer(e.feature_position_deltas())),
        (feat, Usage::of_integer(e.deletion_lengths())),
        (Group::Bases, Usage::of_byte_array(e.stretches_of_bases())),
        (
            Group::QualityScores,
            Usage::of_byte_array(e.stretches_of_quality_scores()),
        ),
        (Group::Bases, Usage::of_byte(e.base_substitution_codes())),
        // Insertion and soft-clip lengths change the alignment span: always read.
        (feat, Usage::of_byte_array(e.insertion_bases())),
        (feat, Usage::of_integer(e.reference_skip_lengths())),
        (feat, Usage::of_integer(e.padding_lengths())),
        (feat, Usage::of_integer(e.hard_clip_lengths())),
        (feat, Usage::of_byte_array(e.soft_clip_bases())),
        (Group::Required, Usage::of_integer(e.mapping_qualities())),
        (Group::Bases, Usage::of_byte(e.bases())),
        (Group::QualityScores, Usage::of_byte(e.quality_scores())),
    ];
    for encoding in compression_header.tag_encodings().values() {
        let mut u = Usage::default();
        Usage::byte_array(encoding.get(), &mut u);
        series.push((Group::Tags, u));
    }

    // Fixpoint: a group is skippable when none of its series reads core bits and none of its
    // blocks is read by a series that is not skipped.
    loop {
        let needed: HashSet<block::ContentId> = series
            .iter()
            .filter(|(g, _)| !skipped.contains(g))
            .flat_map(|(_, u)| u.blocks.iter().copied())
            .collect();
        let before = skipped.len();
        skipped.retain(|&g| {
            series
                .iter()
                .filter(|(sg, _)| *sg == g)
                .all(|(_, u)| !u.core && u.blocks.iter().all(|b| !needed.contains(b)))
        });
        // The features also read BA, BS, BB (bases) and QS, QQ (quality scores): leaving the
        // features unread is only safe if those series are all unread too, or the streams they
        // share with the series still read would fall out of step.
        if !(skipped.contains(&Group::Bases) && skipped.contains(&Group::QualityScores)) {
            skipped.retain(|&g| g != Group::Features);
        }
        if skipped.len() == before {
            break;
        }
    }

    let skip = Skip {
        names: skipped.contains(&Group::Names),
        bases: skipped.contains(&Group::Bases),
        quality_scores: skipped.contains(&Group::QualityScores),
        tags: skipped.contains(&Group::Tags),
        features: skipped.contains(&Group::Features),
        tag_sets: core_only && skipped.contains(&Group::Tags),
    };
    let needed: HashSet<block::ContentId> = series
        .iter()
        .filter(|(g, _)| !skipped.contains(g))
        .flat_map(|(_, u)| u.blocks.iter().copied())
        .collect();
    let blocks = series
        .iter()
        .filter(|(g, _)| skipped.contains(g))
        .flat_map(|(_, u)| u.blocks.iter().copied())
        .filter(|b| !needed.contains(b))
        .collect();
    (skip, blocks)
}
