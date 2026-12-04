//! `@PG` header line handling, mirroring samtools' `sam_hdr_add_pg` behaviour:
//! ID is `samx`, suffixed `.1`, `.2`, … on collision; PP chains to the last
//! program in the existing chain.

use noodles::sam::{
    self,
    header::record::value::{Map, map::Program},
};

/// Append a samx `@PG` line to `header` for the given command line.
pub fn add_pg(header: &mut sam::Header, command_line: &str) {
    let programs = header.programs();
    let base = "samx";
    let mut id = base.to_string();
    let mut n = 0;
    while programs.as_ref().contains_key(id.as_bytes()) {
        n += 1;
        id = format!("{base}.{n}");
    }
    let program = Map::<Program>::builder()
        .insert(sam::header::record::value::map::program::tag::NAME, "samx")
        .insert(
            sam::header::record::value::map::program::tag::VERSION,
            crate::VERSION,
        )
        .insert(
            sam::header::record::value::map::program::tag::COMMAND_LINE,
            command_line,
        )
        .build()
        .expect("valid @PG map");
    // noodles' Programs::add sets PP to the current chain leaf.
    let _ = header.programs_mut().add(id, program);
}

/// Reconstruct a samtools-style `CL:` value from process arguments.
pub fn command_line() -> String {
    let mut args = std::env::args();
    let _ = args.next();
    let mut cl = String::from("samx");
    for a in args {
        cl.push(' ');
        cl.push_str(&a);
    }
    cl
}
