//! `@PG` command-line helper. Adding the line itself is [`crate::header::Header::add_pg`].

/// samtools `stringify_argv`: arguments joined by single spaces, tabs replaced by spaces,
/// first word `samx`.
pub fn command_line() -> String {
    let mut cl = String::from("samx");
    for a in std::env::args_os().skip(1) {
        cl.push(' ');
        cl.push_str(&a.to_string_lossy().replace('\t', " "));
    }
    cl
}
