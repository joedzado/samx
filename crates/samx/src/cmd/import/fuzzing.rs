//! Entry point for fuzzing `samx import` (not a public API).

/// `samx import` on arbitrary FASTQ/FASTA text. The first byte picks the options (bit 0: two
/// files, `-1`/`-2`, else one file; bit 1: an index file, `--i1`; bit 2 `-i`; bit 3 `-U`; bit 4
/// `-T '*'`; bit 5 `--order RO:-4`; bit 6 `-N`; bit 7 FASTQ output instead of SAM); the rest is
/// split at NUL bytes into the files. Output goes to `/dev/null`. Must never panic.
pub fn fuzz(data: &[u8]) {
    let Some((&bits, body)) = data.split_first() else {
        return;
    };
    let mut parts = body.split(|&b| b == 0);
    let dir = std::env::temp_dir().join(format!("samx-import-fuzz-{}", std::process::id()));
    if std::fs::create_dir_all(&dir).is_err() {
        return;
    }
    let mut file = |name: &str| -> Option<String> {
        let path = dir.join(name);
        std::fs::write(&path, parts.next().unwrap_or_default()).ok()?;
        Some(path.to_str()?.to_string())
    };
    let mut argv: Vec<String> = vec!["import".into(), "--no-PG".into(), "-E".into()];
    let mut push = |a: &[&str]| argv.extend(a.iter().map(|s| s.to_string()));
    let Some(f1) = file("r1.fq") else { return };
    if bits & 1 != 0 {
        let Some(f2) = file("r2.fq") else { return };
        push(&["-1", &f1, "-2", &f2]);
    } else {
        push(&["-s", &f1]);
    }
    if bits & 2 != 0 {
        let Some(i1) = file("i1.fq") else { return };
        push(&["--i1", &i1]);
    }
    if bits & 4 != 0 {
        push(&["-i"]);
    }
    if bits & 8 != 0 {
        push(&["-U"]);
    }
    if bits & 16 != 0 {
        push(&["-T", "*"]);
    }
    if bits & 32 != 0 {
        push(&["--order", "RO:-4"]);
    }
    if bits & 64 != 0 {
        push(&["-N"]);
    }
    push(&[
        "-O",
        if bits & 128 != 0 { "fastq" } else { "sam" },
        "-o",
        "/dev/null",
    ]);
    let _ = super::run(&argv);
}
