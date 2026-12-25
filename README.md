# Pauli Effect: Quantum chemistry on GPU, for rust applications

[![Crate](https://img.shields.io/crates/v/pauli_effect.svg)](https://crates.io/crates/pauli_effect)
[![Docs](https://docs.rs/pauli_effect/badge.svg)](https://docs.rs/pauli_effect)
[![PyPI](https://img.shields.io/pypi/v/pauli_effect.svg)](https://pypi.org/project/pauli_effect)

[//]: # ([![DOI]&#40;https://zenodo.org/badge/DOI/10.5281/zenodo.15616833.svg&#41;]&#40;https://doi.org/10.5281/zenodo.15616833&#41;)


A moderately thin wrapper over cuEST. Important: This is Linux only, and requires an Nvidia GPU, and for the computer running it to have the CUDA toolkit installed. If cuEST expands beyond Linux in the future, so will this library's support.

There are two main reasons why you might use this: Speed, and it's a native rust library. On personal computers which have a GPU, this is likely to produce results more quickly than CPU-bound computational chemistry packages like Psi4. Compared to other native Rust libraries for HF and DFT, this is hte only one in a *just works* state, with good performance, as of 2026-12-24.

This library as used by Molchanica as a native computational chemistry backend. There, it can be used interchangeably, or in combination with ORCA, Psi4, PsiSCF, and xTB.

- [cuEST home](https://docs.nvidia.com/cuda/cuest/)
- [cuEST docs](https://docs.nvidia.com/cuda/cuest/)
- [cuEST API](https://docs.nvidia.com/cuda/cuest/c-api/index.html)

- [Molchanica Docs: Quantum chem](https://www.athanorlab.com/docs/quantum_chem.html)
- [Molchanica Docs: GPU](https://www.athanorlab.com/docs/gpu.html)

We use the [Hartree library](https://github.com/nmrtist/hartree) for basis functions.


## Benchmarks

We compare single point energy and geometry optimization of this library on small molecules, compared to the following. These were run on a 9950X CPU and RTX 4080 GPU. It was on WSL: Ubuntu 26. We used R2SCAN-3C, and HF/def2-TVZP methods.

- ORCA on CPU, with 14 cores
- ORCA on GPU (Which also uses cuEST
- Psi4 on CPU with 14 cores
- PySCF on CPU with 14 cores
- PySCF on GPU, using GPU4PyScF (todo: Is this the right name for its GPU integration?)

(todo)

### Single point energy, R2Scan-3C, chorismate, vacuum/gas-phase

| Tool | Energy computed | Time taken | 
| ---- | --------------- | ---------- |
| Pauli Effect | | |
| Orca: CPU |  |  |
| Orca: GPU |  |  |
| Psi4: CPU |  |  |
| PySCF: CPU |  |  |
| PySCF: GPU |  |  |


### Single point energy, HF / Def2-TZVP, ibuprofen, CPCM implicit solvent

| Tool | Energy computed | Time taken | 
| ---- | --------------- | ---------- |
| Pauli Effect | | |
| Orca: CPU |  |  |
| Orca: GPU |  |  |
| Psi4: CPU |  |  |
| PySCF: CPU |  |  |
| PySCF: GPU |  |  |


### Geometry optimization, R2Scan-3C, chorismate, vacuum/gas-phase

| Tool | Final energy computed | Time taken | 
| ---- | --------------- | ---------- |
| Pauli Effect | | |
| Orca: CPU |  |  |
| Orca: GPU |  |  |
| Psi4: CPU |  |  |
| PySCF: CPU |  |  |
| PySCF: GPU |  |  |


## Example use

```rust
// Single-point PBE0/def2-SVP energy and dipole of water.
use pauli_effect::{Basis, Method, Settings, System, solve};

fn main() -> std::io::Result<()> {
    // Atomic numbers and coordinates in Å, then charge and multiplicity.
    let atoms = [
        (8, [0.0, 0.0, 0.0]),
        (1, [0.0, 0.757, 0.586]),
        (1, [0.0, -0.757, 0.586]),
    ];
    let water = System::new(&atoms, 0, 1)?;
    let settings = Settings {
        method: Method::Pbe0,
        basis: Basis::Svp,
        ..Settings::default()
    };

    let energy = solve(&water, &settings, |it| {
        println!("SCF step {}  {:.10} Eh", it.step, it.energy);

        Ok(())
    })?;
    println!("Energy = {:.10} Eh", energy.total);
    println!("Dipole = {:.3} D", energy.properties.dipole_magnitude());

    Ok(())
}
```

```rust
// Evaluate the gradient of stretched H₂, then relax the bond with restricted HF.
use pauli_effect::{Method, Optimization, Settings, System, gradient, optimize};

fn main() -> std::io::Result<()> {
    let atoms = [(1, [0.0, 0.0, 0.0]), (1, [0.0, 0.0, 1.0])];
    let hydrogen = System::new(&atoms, 0, 1)?;
    let settings = Settings {
        method: Method::Rhf,
        ..Settings::default()
    };

    let (energy, grad) = gradient(&hydrogen, &settings, |_| Ok(()))?;
    println!("Initial energy = {:.10} Eh", energy.total);
    for xyz in grad.chunks_exact(3) {
        println!("Gradient = {xyz:?} Eh/bohr");
    }

    let minimum = optimize(&hydrogen, &settings, Optimization::default(), |_| Ok(()))?;
    if !minimum.converged {
        return Err(std::io::Error::other("Geometry did not converge"));
    }

    println!("Final energy = {:.10} Eh", minimum.energy.total);
    for xyz in minimum.energy.properties.system.positions_angstrom() {
        println!("H {xyz:?} Å");
    }

    Ok(())
}
```

## Methods and basis sets supported

(todo: Fill out))