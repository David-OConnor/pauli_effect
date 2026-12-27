//! Run a JSON job in the current directory.

use std::{env, fs, io, path::Path, process::ExitCode};

use pauli_effect::job::{self, Job};

fn run() -> io::Result<()> {
    let path = env::args_os().nth(1).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "Usage: pauli_effect job.json")
    })?;

    let job: Job = serde_json::from_slice(&fs::read(path)?)?;
    let details = job::run(&job, Path::new("."), |note| {
        println!("{note}");

        Ok(())
    })?;

    fs::write("pauli_result.json", serde_json::to_vec_pretty(&details)?)
}

fn main() -> ExitCode {
    if let Err(error) = run() {
        eprintln!("{error}");

        return ExitCode::FAILURE;
    }

    ExitCode::SUCCESS
}
