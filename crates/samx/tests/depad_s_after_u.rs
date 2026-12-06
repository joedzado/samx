//! KNOWN_DIFFERENCES #2: `samtools depad -u -s` (or `-1 -s`) aborts on
//! `assert(compress_level == -1)` (exit 134); samx prints a message and exits 1. The suites
//! cannot hold these cases (they compare against samtools' exit status), so they live here.

use std::path::Path;
use std::process::Command;

#[test]
fn s_after_u_or_1_is_an_error() {
    let sam = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small/depad/m.sam");
    for first in ["-u", "-1"] {
        let out = Command::new(env!("CARGO_BIN_EXE_samx"))
            .args(["depad", first, "-s", sam.to_str().unwrap()])
            .output()
            .expect("run samx");
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{first}: {err}");
        assert!(out.stdout.is_empty(), "{first}");
        assert!(
            err.contains("samx depad: -s cannot follow -u or -1 (samtools aborts on an assertion)"),
            "{first}: {err}"
        );
    }
    // `-s` first, then `-u` or `-1`, runs in both (suite cases opt-s-u, opt-s-1).
    for last in ["-u", "-1"] {
        let out = Command::new(env!("CARGO_BIN_EXE_samx"))
            .args(["depad", "-s", last, sam.to_str().unwrap()])
            .output()
            .expect("run samx");
        assert!(out.status.success(), "{last}");
    }
}
