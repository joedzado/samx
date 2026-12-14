//! CLI drop-in compatibility (`argv[0]` dispatch, `--version`, `--version-only`,
//! `help <subcommand>`) and `SIGPIPE` / `BrokenPipe` handling.

use std::process::{Command, Output, Stdio};

fn samx(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_samx"))
        .args(args)
        .output()
        .expect("run samx")
}

#[cfg(unix)]
fn run_as_argv0(argv0: &str, args: &[&str]) -> Output {
    use std::os::unix::process::CommandExt;
    Command::new(env!("CARGO_BIN_EXE_samx"))
        .arg0(argv0)
        .args(args)
        .output()
        .expect("run samx with custom argv[0]")
}

#[cfg(not(unix))]
fn run_as_argv0(argv0: &str, args: &[&str]) -> Output {
    use std::path::Path;
    let dir = std::env::temp_dir().join(format!("samx-argv0-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create temp dir");
    let stem = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(argv0);
    let exe_name = if stem.to_ascii_lowercase().ends_with(".exe") {
        stem.to_string()
    } else {
        format!("{stem}.exe")
    };
    let dest = dir.join(exe_name);
    std::fs::copy(env!("CARGO_BIN_EXE_samx"), &dest).expect("copy samx binary");
    let out = Command::new(&dest)
        .args(args)
        .output()
        .expect("run copied binary");
    let _ = std::fs::remove_dir_all(&dir);
    out
}

#[test]
fn samx_version_flags() {
    let version = env!("CARGO_PKG_VERSION");

    for flag in ["--version", "version"] {
        let out = samx(&[flag]);
        assert!(out.status.success(), "{flag} failed: {:?}", out.status);
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert_eq!(stdout, format!("samx {version}\n"), "{flag}");
        assert!(out.stderr.is_empty(), "{flag} stderr not empty");
    }

    let out = samx(&["--version-only"]);
    assert!(out.status.success(), "--version-only failed");
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert_eq!(stdout, format!("{version}\n"));
    assert!(out.stderr.is_empty());
}

#[test]
fn samx_help_subcommands_and_aliases() {
    let out = samx(&["help"]);
    assert!(out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Program: samx"), "{stdout}");
    assert!(
        stdout.contains("Usage:   samx <command> [options]"),
        "{stdout}"
    );

    let out = samx(&["help", "view"]);
    assert!(
        out.status.success(),
        "help view failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Usage: samtools view"), "{stdout}");

    // Aliases work through `help <subcommand>` without unrecognized command errors.
    for alias in ["fillmd", "flag", "bam2fq"] {
        let out = samx(&["help", alias]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !stderr.contains("unrecognized command"),
            "alias {alias} not recognized: {stderr}"
        );
    }

    let out = samx(&["help", "nonexistent"]);
    assert_eq!(out.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("[main] unrecognized command 'nonexistent'"),
        "{stderr}"
    );
}

#[test]
fn samtools_argv0_dispatch() {
    let version = env!("CARGO_PKG_VERSION");

    for argv0 in ["samtools", "/usr/local/bin/samtools", "samtools.exe"] {
        let out = run_as_argv0(argv0, &["--version"]);
        assert!(out.status.success(), "{argv0} --version failed");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(
            stdout.starts_with(&format!("samtools 1.25\nUsing samx {version} ")),
            "{argv0}: {stdout}"
        );

        let out = run_as_argv0(argv0, &["--version-only"]);
        assert!(out.status.success(), "{argv0} --version-only failed");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert_eq!(stdout, "1.25+htslib-1.25\n", "{argv0}");
    }

    // No-argument usage exits 1 and mentions samtools on stderr.
    let out = run_as_argv0("samtools", &[]);
    assert_eq!(out.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains(&format!(
            "Program: samtools (samx {version}, samtools 1.25 compatible)"
        )),
        "{stderr}"
    );
    assert!(
        stderr.contains("Usage:   samtools <command> [options]"),
        "{stderr}"
    );

    // `--help` prints samtools-branded usage to stdout and exits 0.
    let out = run_as_argv0("samtools", &["--help"]);
    assert!(out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(
        stdout.contains("Usage:   samtools <command> [options]"),
        "{stdout}"
    );
}

#[test]
fn broken_pipe_does_not_panic() {
    for args in [&["--help"][..], &["--version"][..], &["flags"][..]] {
        let (reader, writer) = std::io::pipe().expect("create pipe");
        drop(reader);
        let out = Command::new(env!("CARGO_BIN_EXE_samx"))
            .args(args)
            .stdout(Stdio::from(writer))
            .stderr(Stdio::piped())
            .output()
            .expect("run samx with closed pipe");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !stderr.contains("panicked at"),
            "{args:?} panicked on closed pipe: {stderr}"
        );
        assert!(
            !stderr.contains("Broken pipe"),
            "{args:?} printed Broken pipe noise: {stderr}"
        );
    }
}
