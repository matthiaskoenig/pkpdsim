//! Build a self-contained model from stdin, writing flat SBML to stdout.
use std::io::{self, Read};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut xml = String::new();
    io::stdin()
        .take(pkpdsim_core::MAX_BYTES as u64 + 1)
        .read_to_string(&mut xml)?;
    print!("{}", pkpdsim_core::build_model(&xml)?);
    Ok(())
}
