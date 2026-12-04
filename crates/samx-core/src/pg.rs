//! `@PG` command-line helper. Adding the line itself is [`crate::header::Header::add_pg`].

/// samtools `stringify_argv`: arguments joined by single spaces, tabs replaced by spaces,
/// first word `samx`.
pub fn command_line() -> String {
    let mut cl = String::from("samx");
    for a in std::env::args().skip(1) {
        cl.push(' ');
        cl.push_str(&a.replace('\t', " "));
    }
    cl
}
