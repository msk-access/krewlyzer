//! What a consensus read says of the molecule it was made from: how many raw reads support each
//! strand. Marianas writes it into the read's name, fgbio into tags. mFSD weighs a fragment by it.

use rust_htslib::bam::record::{Aux, Record};

use crate::fragment::is_marianas;

/// The raw reads behind a pair of Marianas consensus reads, on the positive and the negative strand,
/// from the name both carry:
/// `Marianas:UMI:contig:start:posCount:negCount:contig2:start2:posCount2:negCount2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MarianasCounts {
    /// Of the pair's left read.
    pub first: (u32, u32),
    /// Of its right read, where the name gives them.
    pub second: Option<(u32, u32)>,
}

impl MarianasCounts {
    /// `None` for another caller's name, and for one whose fields are not where they should be.
    pub fn of(name: &[u8]) -> Option<Self> {
        if !is_marianas(name) {
            return None;
        }
        let fields: Vec<&str> = std::str::from_utf8(name).ok()?.split(':').collect();
        if !matches!(fields.len(), 6 | 10) {
            return None; // cut short, or a colon in a contig's name has moved the fields after it
        }
        let counts = |at: usize| Some((fields.get(at)?.parse().ok()?, fields.get(at + 1)?.parse().ok()?));
        Some(Self { first: counts(4)?, second: counts(8) })
    }
}

/// The value of an integer tag, whichever integer type it is stored as.
pub fn int_tag(read: &Record, tag: &[u8; 2]) -> Option<i64> {
    match read.aux(tag).ok()? {
        Aux::I8(v) => Some(v.into()),
        Aux::U8(v) => Some(v.into()),
        Aux::I16(v) => Some(v.into()),
        Aux::U16(v) => Some(v.into()),
        Aux::I32(v) => Some(v.into()),
        Aux::U32(v) => Some(v.into()),
        _ => None,
    }
}

/// A tag that holds a count; `None` for a negative one.
pub fn count_tag(read: &Record, tag: &[u8; 2]) -> Option<u32> {
    int_tag(read, tag).and_then(|v| u32::try_from(v).ok())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn family_counts_come_from_the_name() {
        for (name, want) in [
            ("Marianas:ACT+TTA:2:48033828:4:3:2:48033899:1:2", Some(((4, 3), Some((1, 2))))),
            ("Marianas:ACT+TTA:2:48033828:4:3", Some(((4, 3), None))),
            ("Marianas:ACT+TTA:2:48033828:x:3:2:48033899:1:2", None),
            ("Marianas:ACT", None),
            // A contig with a colon in its name moves every field after it.
            ("Marianas:ACT+TTA:HLA-A*01:01:100:4:3:HLA-A*01:01:170:1:2", None),
            ("Marianas:ACT+TTA:HLA-A*01:01:100:4:3", None),
            ("read:1:2:3:4:5:6:7:8:9", None),
        ] {
            let counts = MarianasCounts::of(name.as_bytes()).map(|c| (c.first, c.second));
            assert_eq!(counts, want, "{name}");
        }
    }
}
