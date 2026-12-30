# Pauli Effect: Quantum chemistry on GPU, for rust applications

[![Crate](https://img.shields.io/crates/v/pauli_effect.svg)](https://crates.io/crates/pauli_effect)
[![Docs](https://docs.rs/pauli_effect/badge.svg)](https://docs.rs/pauli_effect)

[//]: # ([![DOI]&#40;https://zenodo.org/badge/DOI/10.5281/zenodo.15616833.svg&#41;]&#40;https://doi.org/10.5281/zenodo.15616833&#41;)


A moderately thin wrapper over cuEST. Important: This is Linux only, and requires an Nvidia GPU. The computer running it must have the CUDA toolkit installed. If cuEST expands beyond Linux in the future, so will this library.

There are two main reasons why you might use this: Speed, and it's convenient to integrate into Rust applications. On personal computers which have a GPU, this is likely to produce results more quickly than CPU-bound computational chemistry packages. 

For semi-empirical, Grimme tight-binding methods as a native Rust library, see [axtb](https://github.com/atomsforhumanity/axtb). For a more mature Rust HF/DFT library, see [Hartree](https://github.com/nmrtist/hartree).

This library is used by Molchanica as a native computational chemistry backend. There, it can be used interchangeably, or in combination with ORCA, Psi4, PsiSCF, and xTB.

References:
- [cuEST docs](https://docs.nvidia.com/cuda/cuest/)
- [cuEST API](https://docs.nvidia.com/cuda/cuest/c-api/index.html)
- [Molchanica Docs: Quantum chem](https://www.athanorlab.com/docs/quantum_chem.html)
- [Molchanica Docs: GPU](https://www.athanorlab.com/docs/gpu.html)

We use the [Hartree library](https://github.com/nmrtist/hartree) for basis functions.


## Tasks

It can perform the following tasks:
- Single point energy
- Analytic gradients
- Optimize geometry
- Molden orbitals (Useful for visualization)
- Mulliken and Löwdin charges
- Numerical Hessians from analytic gradients (6N displacements, ±0.005 bohr by default)
- Harmonic frequencies, normal modes and IR intensities
- Ideal-gas thermochemistry (RRHO and quasi-RRHO, 1 atm)


## Limitations / not implemented
Common tasks this library does not do:

- QM/MM
- Bond orders
- Potential energy surface (PES) tools
- Non-elastic bonding (NEB)
- Transition state (TS) finding
- Intrinsic reaction coordinates (IRC), e.g. for validating a TS.


## Benchmarks

System used: CPU: 9950X, RTX 4080. WSL, Ubuntu 26.04.

Calculations used closed-shell singlets and density fitting. Grids and fitting bases vary by program. Pauli Effect used native f64 unless marked Auto. Times include solver setup and calculation, and exclude program startup and Python imports.

Tool versions - Psi4: 1.11, PySCF: 2.15.1, GPU4PySCF: 1.9.4, ORCA: 7.0, Hartree: 0.2.3,  this lib's cuEST: 0.3.0. PySCF used `pyscf-dispersion` for D4 and gCP. ORCA used `TightSCF`.

ORCA uses RI-J for r²SCAN-3c, which [disables GPU acceleration](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/gpu.html). The two ORCA CPU rows use the default `def2-mTZVPP/J` and `def2/JK` fitting bases, respectively.

[RustiQ](https://github.com/mveril/RustiQ) 0.1.0-beta.3 supports only gas-phase HF and MP2 at fixed geometries.

### Single point, [chorismate](benchmarks/chorismate.xyz) (−2), r²SCAN-3c, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -837.07843605 | 21.64 |
| Pauli Effect (Auto) | -837.07843605 | 18.88 |
| Psi4 (CPU) | -837.07852573 | 28.81 |
| PySCF (CPU) | -837.07839879 | 67.07 |
| PySCF (GPU) | -837.07839879 | 29.74 |
| ORCA (CPU) | -837.09460746 | 8.49 |
| ORCA (CPU, def2/JK) | -837.07841862 | 9.51 |
| ORCA (GPU) | Unsupported | — |
| Hartree | -837.07999219 | 21.29 |
| RustiQ | Unsupported | — |

### Single point, [(S)-ibuprofen](benchmarks/ibuprofen.xyz), HF/def2-TZVP, C-PCM (water)

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -652.77787950 | 54.29 |
| Pauli Effect (Auto) | -652.77787950 | 21.87 |
| Psi4 (CPU) | -652.77820051 | 62.75 |
| PySCF (CPU) | -652.77787950 | 151.94 |
| PySCF (GPU) | -652.77787950 | 13.17 |
| ORCA (CPU) | -652.77781100 | 40.14 |
| ORCA (GPU) | -652.77781101 | 14.44 |
| Hartree | Timed out | — |
| RustiQ | Does not support C-PCM | — |

### Geometry optimization, [chorismate](benchmarks/chorismate.xyz) (−2), r²SCAN-3c, gas phase

| Tool | Final energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -837.08621368 | 582.27 |
| Pauli Effect (Auto) | -837.08621368 | 578.99 |
| Psi4 (CPU) | -837.08638357 | 324.96 |
| PySCF (CPU) | Timed out | — |
| PySCF (GPU) | -837.08635960 | 578.65 |
| ORCA (CPU) | -837.10246506 | 88.20 |
| ORCA (CPU, def2/JK) | -837.08637055 | 107.48 |
| ORCA (GPU) | Unsupported | — |
| Hartree | Failed | — |
| RustiQ | Unsupported | — |

### Single point, [water](benchmarks/water.xyz), PBE0/def2-SVP, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -76.27625821 | 1.03 |
| Pauli Effect (Auto) | -76.27625821 | 0.93 |
| Psi4 (CPU) | -76.27626024 | 0.51 |
| PySCF (CPU) | -76.27626024 | 0.19 |
| PySCF (GPU) | -76.27626024 | 3.18 |
| ORCA (CPU) | -76.27626865 | 2.13 |
| ORCA (GPU) | -76.27626865 | 2.56 |
| Hartree | -76.27626038 | 0.10 |
| RustiQ | Unsupported | — |

### Single point, [benzene](benchmarks/benzene.xyz), PBE0/def2-SVP, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -231.80174149 | 1.42 |
| Pauli Effect (Auto) | -231.80174149 | 1.58 |
| Psi4 (CPU) | -231.80173647 | 1.29 |
| PySCF (CPU) | -231.80173664 | 1.48 |
| PySCF (GPU) | -231.80173664 | 4.87 |
| ORCA (CPU) | -231.80177356 | 3.18 |
| ORCA (GPU) | -231.80177356 | 3.48 |
| Hartree | -231.80173928 | 0.71 |
| RustiQ | Unsupported | — |


## Methods and basis sets supported

All tasks require closed-shell singlets (multiplicity 1). The default is **r²SCAN-3c in vacuum**.

### Methods with a selectable basis

Choose `Settings.method` and `Settings.basis` independently for these methods. See the [cuEST 0.3 functional table](https://docs.nvidia.com/cuda/cuest/0.3.0/index.html#density-functionals) for Libxc identifiers.

| Family | Methods (`Method` variants) |
| --- | --- |
| Hartree–Fock | RHF (`Rhf`) |
| LDA | SVWN5 (`Svwn5`) |
| GGA | BLYP (`Blyp`), PBE (`Pbe`) |
| Meta-GGA | M06-L (`M06l`), r²SCAN (`R2scan`), B97M-V (`B97mv`) |
| Hybrid GGA | B3LYP (VWN1, `B3lyp1`), B3LYP (VWN5, `B3lyp5`), B97 (`B97`), PBE0 (`Pbe0`) |
| Hybrid meta-GGA | M06 (`M06`), M06-2X (`M062x`) |
| Range-separated hybrid GGA | CAM-B3LYP (`CamB3lyp`), HSE06 (`Hse06`), LC-ωPBE (WHS, `LcWpbe`), LC-ωPBEh (WHS, `LcWpbeh`) |
| Range-separated hybrid GGA, ωB97X family | ωB97X (`Wb97x`), ωB97X-V (`Wb97xv`), ωB97X-D (`Wb97xd`), ωB97X-D3(0) (`Wb97xd3`), ωB97X-D3(BJ) (`Wb97xd3bj`), ωB97X-D4 (`Wb97xd4`) |
| Range-separated hybrid meta-GGA | ωB97M-V (`Wb97mv`) |

The three `-V` methods include VV10 nonlocal correlation. ωB97X-D3(BJ), ωB97X-D4, and ωB97X-3c use the ωB97X-V functional with dispersion in place of VV10.

### Composite methods

The 3c methods override `Settings.basis`.

| Method | Rust variant | Fixed basis | Corrections |
| --- | --- | --- | --- |
| r²SCAN-3c (default) | `Method::R2scan3c` | def2-mTZVPP | D4 + gCP |
| B3LYP-3c | `Method::B3lyp3c` | def2-mSVP | D3(BJ)-ATM + gCP |
| ωB97X-3c | `Method::Wb97x3c` | Grimme vDZP | D4 |


### Basis sets

| Orbital basis | Rust variant | Elements |
| --- | --- | --- |
| def2-SVP (default for selectable bases) | `Basis::Svp` | H–Kr |
| def2-TZVP | `Basis::Tzvp` | H–Kr |
| def2-TZVPP | `Basis::Tzvpp` | H–Kr |
| def2-SVPD | `Basis::Svpd` | H–Kr |
| def2-TZVPD | `Basis::Tzvpd` | H–Kr |
| def2-TZVPPD | `Basis::Tzvppd` | H–Kr |
| cc-pVDZ | `Basis::CcPvdz` | H–Ar |

All bases use spherical Gaussian functions. The three fixed bases cover H–Kr. Only ωB97X-3c uses effective core potentials (B–Kr). Density fitting with `def2-universal-jkfit` is on by default for the def2 and 3c bases. Set `Settings.density_fitting` to `false` for direct integrals. cc-pVDZ always uses direct integrals.

Implicit solvent (C-PCM or COSMO) further limits element coverage to H–Ca and Ni–Kr.

### SCF settings

The first geometry uses a superposition of atomic densities (`Guess::Atomic`). Set `Settings.guess` to `Guess::Core` for the core Hamiltonian guess. Optimization steps reuse the previous orbitals.

This lib uses f64 by default. Set `Settings.math_mode` to `MathMode::Auto` to let cuEST accelerate early SCF iterations using mixed precision. The solver finishes in f64. `set_reference()` selects native f64 throughout; see the cuEST docs for details.


## Example use

Single-point PBE0/def2-SVP energy and dipole of water:
```rust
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

Evaluate the gradient of stretched H₂, then relax the bond with restricted HF:

```rust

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
