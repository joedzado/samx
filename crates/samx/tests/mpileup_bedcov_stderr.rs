//! What `mpileup` and `bedcov` print on stderr, which the suites do not compare: htslib's lines
//! when an index cannot be loaded (or is older than its data file), and mpileup's sample count.
//! The expected text is samtools 1.25's on the same inputs.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, UNIX_EPOCH};

fn data(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/small")
        .join(rel)
}

/// A fresh scratch directory (removed when dropped).
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let d = std::env::temp_dir().join(format!("samx-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }

    fn path(&self, f: &str) -> String {
        self.0.join(f).to_str().unwrap().to_string()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn samx(args: &[&str]) -> (Option<i32>, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_samx"))
        .args(args)
        .output()
        .expect("run samx");
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn index_load_errors() {
    let s = Scratch::new("idx-errors");
    let bam = data("bedcov/a.bam");
    let cram = data("bedcov/a.cram");
    let bed = data("bedcov/regions.bed");
    let bed = bed.to_str().unwrap();
    let noidx = s.path("noidx.bam");
    fs::copy(&bam, &noidx).unwrap();
    let badidx = s.path("badidx.bam");
    fs::copy(&bam, &badidx).unwrap();
    fs::write(s.path("badidx.bam.bai"), "garbage").unwrap();
    let trunc = s.path("trunc.bai");
    fs::write(&trunc, b"BAI\x01\0\0").unwrap();
    let missing = s.path("missing.bai");
    let noidx_cram = s.path("noidx.cram");
    fs::copy(&cram, &noidx_cram).unwrap();
    let badidx_cram = s.path("badidx.cram");
    fs::copy(&cram, &badidx_cram).unwrap();
    fs::write(s.path("badidx.cram.crai"), "garbage").unwrap();
    let missing_crai = s.path("missing.crai");

    let r = ["-r", "chr1:1-100"];
    let mp = |extra: &[&str], fname: &str, htslib: &str| {
        let mut args = vec!["mpileup"];
        args.extend_from_slice(&r);
        args.extend_from_slice(extra);
        let (code, err) = samx(&args);
        assert_eq!(code, Some(1), "{args:?}: {err}");
        assert_eq!(
            err,
            format!("{htslib}[mpileup] fail to load index for {fname}\n"),
            "{args:?}"
        );
    };
    let lost =
        |p: &str| format!("[E::idx_find_and_load] Could not retrieve index file for '{p}'\n");
    let bad = |p: &str, why: &str| {
        format!("[E::hts_idx_load3] Could not load local index file '{p}' : {why}\n")
    };
    mp(&[&noidx], &noidx, &lost(&noidx));
    mp(
        &["-X", &noidx, &missing],
        &noidx,
        &bad(&missing, "No such file or directory"),
    );
    mp(
        &["-X", &noidx, &trunc],
        &noidx,
        &bad(&trunc, "No such file or directory"),
    );
    mp(
        &[&badidx],
        &badidx,
        &bad(&format!("{badidx}.bai"), "Invalid argument"),
    );
    let delim = format!("{noidx}##idx##{missing}");
    mp(
        &[&delim],
        &delim,
        &bad(&missing, "No such file or directory"),
    );
    mp(
        &[&noidx_cram],
        &noidx_cram,
        &format!("[E::cram_index_load] Could not retrieve index file for '{noidx_cram}'\n"),
    );
    mp(&[&badidx_cram], &badidx_cram, "");
    mp(
        &["-X", &noidx_cram, &missing_crai],
        &noidx_cram,
        &format!("[E::cram_index_load] Could not open index file '{missing_crai}'\n"),
    );
    let sam = data("bedcov/a.sam");
    let sam = sam.to_str().unwrap();
    mp(&[sam], sam, &lost(sam));

    let bc = |extra: &[&str], fname: &str, htslib: &str| {
        let mut args = vec!["bedcov"];
        args.extend_from_slice(extra);
        let (code, err) = samx(&args);
        assert_eq!(code, Some(2), "{args:?}: {err}");
        assert_eq!(
            err,
            format!("{htslib}ERROR: fail to open index BAM file '{fname}'\n"),
            "{args:?}"
        );
    };
    bc(&[bed, &noidx], &noidx, &lost(&noidx));
    bc(
        &["-X", bed, &noidx, &missing],
        &noidx,
        &bad(&missing, "No such file or directory"),
    );
    bc(
        &[bed, &badidx],
        &badidx,
        &bad(&format!("{badidx}.bai"), "Invalid argument"),
    );
    bc(
        &[bed, &noidx_cram],
        &noidx_cram,
        &format!("[E::cram_index_load] Could not retrieve index file for '{noidx_cram}'\n"),
    );
    bc(&[bed, sam], sam, &lost(sam));
}

#[test]
fn index_older_than_data() {
    let s = Scratch::new("idx-old");
    let bam = s.path("old.bam");
    let bai = s.path("old.bam.bai");
    fs::copy(data("bedcov/a.bam"), &bam).unwrap();
    fs::copy(data("bedcov/a.bam.bai"), &bai).unwrap();
    fs::File::options()
        .write(true)
        .open(&bai)
        .unwrap()
        .set_modified(UNIX_EPOCH + Duration::from_secs(946_684_800))
        .unwrap();
    let warn = format!("[W::hts_idx_load3] The index file is older than the data file: {bai}\n");
    let (code, err) = samx(&["mpileup", "-r", "chr1:1-3", &bam]);
    assert_eq!(code, Some(0), "{err}");
    assert_eq!(err, format!("{warn}[mpileup] 1 samples in 1 input files\n"));
    let bed = data("bedcov/regions.bed");
    let (code, err) = samx(&["bedcov", bed.to_str().unwrap(), &bam]);
    assert_eq!(code, Some(0), "{err}");
    assert_eq!(err, warn);
}

#[test]
fn sample_count() {
    let s = Scratch::new("samples");
    let m1 = data("mpileup/mpileup.1.bam");
    let m2 = data("mpileup/mpileup.2.bam");
    let (m1, m2) = (m1.to_str().unwrap(), m2.to_str().unwrap());
    let hsq = data("mpileup/hsq.sam");
    let hsq = hsq.to_str().unwrap();
    let rec = "r\t0\tc\t3\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n";
    let sq = "@SQ\tSN:c\tLN:40\n";
    let rg1 = s.path("rg1.sam");
    fs::write(
        &rg1,
        format!("{sq}@RG\tID:a\tSM:s1\n@RG\tID:b\tSM:s2\n{rec}"),
    )
    .unwrap();
    let rg2 = s.path("rg2.sam");
    fs::write(&rg2, format!("{sq}@RG\tID:x\tSM:s1\n{rec}")).unwrap();
    // bam_smpl_add finds "@RG" anywhere in the header text, even inside a comment.
    let rg3 = s.path("rg3.sam");
    fs::write(
        &rg3,
        format!("{sq}@CO\tsee @RG\tID:q\tSM:hidden\n@RG\tID:z\n{rec}"),
    )
    .unwrap();
    let cases: &[(&[&str], &str)] = &[
        (&[m1, m2, "-r", "17:100-101"], "2 samples in 2"),
        (&["-R", m1, m2, "-r", "17:100-101"], "2 samples in 2"),
        (&[m1, m1, "-r", "17:100-101"], "1 samples in 2"),
        (&[hsq, hsq], "1 samples in 2"),
        (&[&rg1, &rg2, &rg3], "3 samples in 3"),
        (&[&rg2, &rg2], "1 samples in 2"),
        // `max_depth * n` is a C int: 2 inputs wrap below 1M, so no warning.
        (&["-d", "2147483647", hsq, hsq], "1 samples in 2"),
    ];
    for (args, want) in cases {
        let mut a = vec!["mpileup"];
        a.extend_from_slice(args);
        let (code, err) = samx(&a);
        assert_eq!(code, Some(0), "{a:?}: {err}");
        assert_eq!(err, format!("[mpileup] {want} input files\n"), "{a:?}");
    }
    let (code, err) = samx(&["mpileup", "-d", "2147483647", hsq]);
    assert_eq!(code, Some(0), "{err}");
    assert_eq!(
        err,
        "[mpileup] 1 samples in 1 input files\n\
         [mpileup] Combined max depth is above 1M. Potential memory hog!\n"
    );
}
