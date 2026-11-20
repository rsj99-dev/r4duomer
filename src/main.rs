//! `r5duomer` command-line entry point.

use std::process::ExitCode;

use clap::Parser;
use r5duomer::cli::Cli;

fn main() -> ExitCode {
    let cli = Cli::parse();
    match r5duomer::commands::run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
