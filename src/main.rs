//! `r4duomer` command-line entry point.

use std::process::ExitCode;

use clap::Parser;
use r4duomer::cli::Cli;

fn main() -> ExitCode {
    let cli = Cli::parse();
    match r4duomer::commands::run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
