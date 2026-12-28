//! Which reads extraction uses.

use rust_htslib::bam::Record;

/// Extraction's read filter.
#[derive(Debug, Clone, Copy)]
pub struct FilterPolicy {
    pub mapq: u8,
    pub min_len: u32,
    pub max_len: u32,
    pub skip_duplicates: bool,
    pub require_proper_pair: bool,
}

impl FilterPolicy {
    /// Whether `read` can be one of a fragment's two reads: mapped, primary, not QC-fail, and with
    /// a template length within the limits. Any other read is in no fragment record.
    pub fn takes(&self, read: &Record) -> bool {
        !read.is_unmapped()
            && !read.is_secondary()
            && !read.is_supplementary()
            && !read.is_quality_check_failed()
            && (u64::from(self.min_len)..=u64::from(self.max_len)).contains(&read.insert_size().unsigned_abs())
    }

    /// Whether a read it takes is counted: its MAPQ, and the duplicate and proper-pair flags where
    /// the run asks for them. A read that does not pass stays in its fragment's record, which so
    /// tells a refused mate from an absent one.
    pub fn passes(&self, read: &Record) -> bool {
        read.mapq() >= self.mapq
            && !(self.skip_duplicates && read.is_duplicate())
            && (!self.require_proper_pair || (read.is_paired() && read.is_proper_pair()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PROPER: u16 = 0x1 | 0x2;

    /// One read against the default policy, and against one that keeps duplicates and asks for no
    /// proper pair: (what it is, flags, MAPQ, TLEN, taken, passes the first, passes the second).
    #[test]
    fn each_flag_and_limit_takes_or_passes_a_read_as_the_policy_says() {
        let strict =
            FilterPolicy { mapq: 20, min_len: 65, max_len: 400, skip_duplicates: true, require_proper_pair: true };
        let loose = FilterPolicy { skip_duplicates: false, require_proper_pair: false, ..strict };
        for (what, flags, mapq, tlen, taken, passes_strict, passes_loose) in [
            ("a proper pair's read", PROPER, 30, 150, true, true, true),
            ("the same, rightmost", PROPER, 30, -150, true, true, true),
            ("unmapped", PROPER | 0x4, 30, 150, false, true, true),
            ("secondary", PROPER | 0x100, 30, 150, false, true, true),
            ("supplementary", PROPER | 0x800, 30, 150, false, true, true),
            ("QC-fail", PROPER | 0x200, 30, 150, false, true, true),
            ("one base too short", PROPER, 30, 64, false, true, true),
            ("the shortest", PROPER, 30, -65, true, true, true),
            ("the longest", PROPER, 30, 400, true, true, true),
            ("one base too long", PROPER, 30, -401, false, true, true),
            ("a duplicate", PROPER | 0x400, 30, 150, true, false, true),
            ("not a proper pair", 0x1, 30, 150, true, false, true),
            ("a proper-pair flag on an unpaired read", 0x2, 30, 150, true, false, true),
            ("MAPQ at the limit", PROPER, 20, 150, true, true, true),
            ("MAPQ below it", PROPER, 19, 150, true, false, false),
        ] {
            let mut read = Record::new();
            read.set_flags(flags);
            read.set_mapq(mapq);
            read.set_insert_size(tlen);
            assert_eq!(
                (strict.takes(&read), strict.passes(&read), loose.passes(&read)),
                (taken, passes_strict, passes_loose),
                "{what}"
            );
        }
    }
}
