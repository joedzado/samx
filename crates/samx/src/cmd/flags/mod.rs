//! `samx flags`: a port of samtools 1.25 `main_flags` (`bam_flags.c`). Each argument is a flag
//! number (C `strtol` base 0) or a comma-separated list of names (htslib `bam_str2flag`, shared
//! with `depth`), printed as `0x%x\t%d\t<names>` (htslib `bam_flag2str`).

use std::io::Write;

use anyhow::Result;

use crate::cmd::depth::input::str2flag;

/// The flag bits in `bam_flag2str` order, with the usage descriptions.
const FLAGS: [(i32, &str, &str); 12] = [
    (
        0x1,
        "PAIRED",
        "paired-end / multiple-segment sequencing technology",
    ),
    (
        0x2,
        "PROPER_PAIR",
        "each segment properly aligned according to aligner",
    ),
    (0x4, "UNMAP", "segment unmapped"),
    (0x8, "MUNMAP", "next segment in the template unmapped"),
    (0x10, "REVERSE", "SEQ is reverse complemented"),
    (
        0x20,
        "MREVERSE",
        "SEQ of next segment in template is rev.complemented",
    ),
    (0x40, "READ1", "the first segment in the template"),
    (0x80, "READ2", "the last segment in the template"),
    (0x100, "SECONDARY", "secondary alignment"),
    (
        0x200,
        "QCFAIL",
        "not passing quality controls or other filters",
    ),
    (0x400, "DUP", "PCR or optical duplicate"),
    (0x800, "SUPPLEMENTARY", "supplementary alignment"),
];

/// htslib `bam_flag2str`: the names of the set bits, comma-separated (bits above 0x800 are
/// not named).
pub fn flag2str(flag: i32) -> String {
    let mut s = String::new();
    for &(bit, name, _) in &FLAGS {
        if flag & bit != 0 {
            if !s.is_empty() {
                s.push(',');
            }
            s.push_str(name);
        }
    }
    s
}

/// samtools `usage()`: one line per flag, `%#6x %5d  %-15s%s`.
fn usage() -> String {
    let mut s = String::from(
        "About: Convert between textual and numeric flag representation\n\
         Usage: samtools flags FLAGS...\n\
         \n\
         Each FLAGS argument is either an INT (in decimal/hexadecimal/octal) representing\n\
         a combination of the following numeric flag values, or a comma-separated string\n\
         NAME,...,NAME representing a combination of the following flag names:\n\
         \n",
    );
    for &(bit, _, desc) in &FLAGS {
        // C `%#6x`: `0x` prefix included in the width of 6.
        let hex = format!("{bit:#x}");
        s.push_str(&format!("{hex:>6} {bit:>5}  {:<15}{desc}\n", flag2str(bit)));
    }
    s
}

pub fn run(args: &[String]) -> Result<u8> {
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    if args.is_empty() {
        let _ = out.write_all(usage().as_bytes());
        let _ = out.flush();
        return Ok(0);
    }
    for a in args {
        let mask = str2flag(a);
        if mask < 0 {
            let _ = out.flush();
            eprintln!("samtools flags: Could not parse \"{a}\"");
            eprint!("{}", usage());
            return Ok(1);
        }
        let _ = writeln!(out, "{mask:#x}\t{mask}\t{}", flag2str(mask));
    }
    let _ = out.flush();
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(flag2str(0), "");
        assert_eq!(flag2str(0x5), "PAIRED,UNMAP");
        assert_eq!(flag2str(0xfff), FLAGS.map(|f| f.1).join(","));
        assert_eq!(flag2str(0x1000), "");
    }

    #[test]
    fn usage_lines() {
        let u = usage();
        assert!(u.contains("\n   0x1     1  PAIRED         paired-end"));
        assert!(u.contains("\n 0x800  2048  SUPPLEMENTARY  supplementary alignment\n"));
    }
}
