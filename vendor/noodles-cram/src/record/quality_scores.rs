use std::io;

use noodles_sam as sam;

use super::Feature;

// samx patch: htslib and the CRAM spec use 0xFF for "quality not stored" (printed as `*`).
const MISSING: u8 = 0xff;

pub struct QualityScores<'r, 'c: 'r> {
    features: &'r [Feature<'c>],
    read_length: usize,
}

impl<'r, 'c: 'r> QualityScores<'r, 'c> {
    pub fn new(features: &'r [Feature<'c>], read_length: usize) -> Self {
        Self {
            features,
            read_length,
        }
    }

    fn clone_to_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();
        from_features(self.features, self.read_length, dst);
    }
}

/// samx patch: the quality scores of a record that does not store them as an array, as htslib's
/// `cram_decode_seq` makes them: missing (0xFF), except that a quality feature (`B`, `Q`, `q`)
/// fills the whole read with 30 (`?`) first when the first score is still missing.
pub(crate) fn from_features(features: &[Feature<'_>], read_length: usize, dst: &mut Vec<u8>) {
    let start = dst.len();
    dst.resize(start + read_length, MISSING);
    let dst = &mut dst[start..];
    let prepare = |dst: &mut [u8]| {
        if dst.first() == Some(&MISSING) {
            dst.fill(30);
        }
    };

    for feature in features {
        match feature {
            Feature::Scores {
                position,
                quality_scores,
            } => {
                prepare(dst);
                let start = usize::from(*position) - 1;
                if let Some(d) = dst.get_mut(start..start + quality_scores.len()) {
                    d.copy_from_slice(quality_scores);
                }
            }
            Feature::ReadBase {
                position,
                quality_score,
                ..
            }
            | Feature::QualityScore {
                position,
                quality_score,
            } => {
                prepare(dst);
                if let Some(d) = dst.get_mut(usize::from(*position) - 1) {
                    *d = *quality_score;
                }
            }
            _ => {}
        }
    }
}

impl sam::alignment::record::QualityScores for QualityScores<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        // samx patch: htslib's fill rule (see `from_features`) needs the whole read.
        let mut buf = Vec::new();
        self.clone_to_vec(&mut buf);
        Box::new(buf.into_iter().map(Ok))
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        self.clone_to_vec(dst);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use noodles_core::Position;

    use super::*;

    #[test]
    fn test_clone_into_vec() {
        let mut buf = Vec::new();

        let features = [
            Feature::ReadBase {
                position: const { Position::new(2).unwrap() },
                base: b'A',
                quality_score: 5,
            },
            Feature::QualityScore {
                position: const { Position::new(3).unwrap() },
                quality_score: 8,
            },
            Feature::Scores {
                position: const { Position::new(5).unwrap() },
                quality_scores: Cow::from(&[13, 21]),
            },
        ];

        let quality_scores = QualityScores::new(&features, 8);
        quality_scores.clone_to_vec(&mut buf);
        // htslib fills the read with 30 at the first quality feature.
        assert_eq!(buf, [30, 5, 8, 30, 13, 21, 30, 30]);

        buf.clear();
        let quality_scores = QualityScores::new(&[], 1);
        quality_scores.clone_to_vec(&mut buf);
        assert_eq!(buf, [MISSING]);
    }
}
