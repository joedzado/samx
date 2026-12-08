#[cfg(test)]
mod iter;

use noodles_core::Position;
use noodles_sam as sam;

use super::Feature;
use crate::container::compression_header::preservation_map::{
    SubstitutionMatrix, substitution_matrix::Base,
};

pub(super) struct Sequence<'r, 'c: 'r> {
    reference_sequence: Option<&'c [u8]>,
    substitution_matrix: &'r SubstitutionMatrix,
    features: &'r [Feature<'c>],
    alignment_start: Position,
    read_length: usize,
}

impl<'r, 'c: 'r> Sequence<'r, 'c> {
    pub(super) fn new(
        reference_sequence: Option<&'c [u8]>,
        substitution_matrix: &'r SubstitutionMatrix,
        features: &'r [Feature<'c>],
        alignment_start: Position,
        read_length: usize,
    ) -> Self {
        Self {
            reference_sequence,
            substitution_matrix,
            features,
            alignment_start,
            read_length,
        }
    }

    /// The reference bases `start..start + len` (0-based), as htslib's `cram_decode_seq` gives
    /// them: `N` past the end of the reference or with no reference at all.
    fn extend_reference(&self, dst: &mut Vec<u8>, start: usize, len: usize) {
        // samx patch: a read past the reference end, or with no reference, was an index or
        // `expect` panic.
        let reference = self.reference_sequence.unwrap_or_default();
        let available = reference
            .get(start.min(reference.len())..)
            .unwrap_or_default();
        let n = len.min(available.len());
        dst.extend_from_slice(&available[..n]);
        dst.resize(dst.len() + (len - n), b'N');
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();
        dst.reserve(self.read_length.min(1 << 16));

        let mut reference_position = usize::from(self.alignment_start) - 1;
        let mut read_position: usize = 1;

        for feature in self.features {
            if matches!(
                feature,
                Feature::Scores { .. } | Feature::QualityScore { .. }
            ) {
                continue;
            }

            // samx patch: overlapping features (a position before the read position) were an
            // underflow panic.
            let feature_position = usize::from(feature.position());
            let match_len = feature_position.saturating_sub(read_position);

            if match_len > 0 {
                self.extend_reference(dst, reference_position, match_len);
                reference_position = reference_position.saturating_add(match_len);
                read_position = read_position.saturating_add(match_len);
            }

            match feature {
                Feature::Bases { bases, .. } => {
                    dst.extend_from_slice(bases);
                    reference_position = reference_position.saturating_add(bases.len());
                    read_position = read_position.saturating_add(bases.len());
                }
                Feature::ReadBase { base, .. } => {
                    dst.push(*base);
                    reference_position = reference_position.saturating_add(1);
                    read_position = read_position.saturating_add(1);
                }
                Feature::Substitution { code, .. } => {
                    let raw_reference_base = self
                        .reference_sequence
                        .and_then(|s| s.get(reference_position).copied())
                        .unwrap_or(b'N');
                    let reference_base = Base::try_from(raw_reference_base).unwrap_or(Base::N);

                    let read_base = self.substitution_matrix.get(reference_base, *code);

                    let raw_read_base = if raw_reference_base.is_ascii_lowercase() {
                        u8::from(read_base).to_ascii_lowercase()
                    } else {
                        u8::from(read_base)
                    };

                    dst.push(raw_read_base);

                    reference_position = reference_position.saturating_add(1);
                    read_position = read_position.saturating_add(1);
                }
                Feature::Insertion { bases, .. } | Feature::SoftClip { bases, .. } => {
                    dst.extend_from_slice(bases);
                    read_position = read_position.saturating_add(bases.len());
                }
                Feature::Deletion { len, .. } | Feature::ReferenceSkip { len, .. } => {
                    reference_position = reference_position.saturating_add(*len);
                }
                Feature::InsertBase { base, .. } => {
                    dst.push(*base);
                    read_position = read_position.saturating_add(1);
                }
                Feature::Padding { .. } | Feature::HardClip { .. } => {}
                Feature::Scores { .. } | Feature::QualityScore { .. } => unreachable!(),
            }
        }

        if read_position <= self.read_length {
            let len = self.read_length - read_position + 1;
            self.extend_reference(dst, reference_position, len);
        }
    }
}

impl sam::alignment::record::Sequence for Sequence<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    fn get(&self, i: usize) -> Option<u8> {
        self.iter().nth(i)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
        // samx patch: the lazy `Iter` indexes the reference unchecked and panics without one;
        // the bases come from the checked `clone_into_vec` instead.
        let mut bases = Vec::new();
        self.clone_into_vec(&mut bases);
        Box::new(bases.into_iter())
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        self.clone_into_vec(dst);
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    #[test]
    fn test_clone_into_vec() {
        let reference_sequence = b"CGTCYCGTAACACTAG";
        let substitution_matrix = SubstitutionMatrix::default();

        let features = [
            Feature::Bases {
                position: const { Position::new(2).unwrap() },
                bases: Cow::from(b"A"),
            },
            Feature::Scores {
                position: const { Position::new(2).unwrap() },
                quality_scores: Cow::from(&[0]),
            },
            Feature::ReadBase {
                position: const { Position::new(3).unwrap() },
                base: b'C',
                quality_score: 0,
            },
            Feature::Substitution {
                position: const { Position::new(4).unwrap() },
                code: 0b00,
            },
            Feature::Substitution {
                position: const { Position::new(5).unwrap() },
                code: 0b11,
            },
            Feature::Insertion {
                position: const { Position::new(6).unwrap() },
                bases: Cow::from(b"G"),
            },
            Feature::Deletion {
                position: const { Position::new(7).unwrap() },
                len: 1,
            },
            Feature::InsertBase {
                position: const { Position::new(7).unwrap() },
                base: b'A',
            },
            Feature::QualityScore {
                position: const { Position::new(7).unwrap() },
                quality_score: 0,
            },
            Feature::ReferenceSkip {
                position: const { Position::new(8).unwrap() },
                len: 1,
            },
            Feature::SoftClip {
                position: const { Position::new(8).unwrap() },
                bases: Cow::from(b"T"),
            },
            Feature::Padding {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
            Feature::HardClip {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
        ];

        let sequence = Sequence::new(
            Some(reference_sequence),
            &substitution_matrix,
            &features,
            Position::MIN,
            9,
        );

        let mut actual = Vec::new();
        sequence.clone_into_vec(&mut actual);
        assert_eq!(actual, b"CACATGATT");
    }
}
