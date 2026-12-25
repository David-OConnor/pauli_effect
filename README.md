# Pauli Effect: Quantum chemistry on GPU, for rust applications

[![Crate](https://img.shields.io/crates/v/pauli_effect.svg)](https://crates.io/crates/pauli_effect)
[![Docs](https://docs.rs/pauli_effect/badge.svg)](https://docs.rs/pauli_effect)

[//]: # ([![DOI]&#40;https://zenodo.org/badge/DOI/10.5281/zenodo.15616833.svg&#41;]&#40;https://doi.org/10.5281/zenodo.15616833&#41;)


A moderately thin wrapper over cuEST. Important: This is Linux only, and requires an Nvidia GPU. The computer running it must have the CUDA toolkit installed. If cuEST expands beyond Linux in the future, so will this library's support.

There are two main reasons why you might use this: Speed, and it's convenient to integrate into Rust applications. On personal computers which have a GPU, this is likely to produce results more quickly than CPU-bound computational chemistry packages like Psi4. Compared to other native Rust libraries for HF and DFT, this is the only one in a *just works* state, with good performance, as of 2026-12-24. For semi-empirical methods in rust, see [axtb](https://github.com/atomsforhumanity/axtb).

This library is used by Molchanica as a native computational chemistry backend. There, it can be used interchangeably, or in combination with ORCA, Psi4, PsiSCF, and xTB.

References:
- [cuEST home](https://docs.nvidia.com/cuda/cuest/)
- [cuEST docs](https://docs.nvidia.com/cuda/cuest/)
- [cuEST API](https://docs.nvidia.com/cuda/cuest/c-api/index.html)
- [Molchanica Docs: Quantum chem](https://www.athanorlab.com/docs/quantum_chem.html)
- [Molchanica Docs: GPU](https://www.athanorlab.com/docs/gpu.html)

We use the [Hartree library](https://github.com/nmrtist/hartree) for basis functions.


## Tasks

It can perform the following tasks:
- Single point energy computation
- Compute analytic gradients
- Optimize geometry
- Save Molden orbitals (Useful for visualization)
- Compute Mulliken and Löwdin charges


## Limitations / not implemented

Common tasks this library does not do:

- Compute and save hessians
- Compute and display vibrational frequencies
- Thermochemistry
- QM/MM
- Compute bond orders


## Benchmarks

WSL 2, Ubuntu 26.04, Ryzen 9 9950X (14 CPU threads per job), RTX 4080 (16 GB). Each time is for one run. Some CPU and GPU jobs overlapped. A dash means not run.

All calculations used closed-shell singlets and density fitting. Grids and fitting bases vary by program. Both Rust libraries used release builds. Pauli Effect used cuEST 0.3.0. We ran native FP64 and Auto back to back for each single point. Auto allows mixed precision in early SCF iterations and finishes in native FP64. In these tables, timing includes solver setup and calculation, and excludes launching the program and importing Python libraries.

Hartree 0.2.3, Psi4 1.11, PySCF 2.15.1 and GPU4PySCF 1.9.4. PySCF used `pyscf-dispersion` for D4 and gCP. GPU4PySCF DFT runs needed `CUDA_LAUNCH_BLOCKING=1` on this setup.

### Single point, [chorismate](benchmarks/chorismate.xyz) (−2), r²SCAN-3c, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -837.07843605 | 21.64 |
| Pauli Effect (Auto) | -837.07843605 | 18.88 |
| Hartree | -837.07999219 | 21.29 |
| Psi4 (CPU) | -837.07852573 | 28.81 |
| PySCF (CPU) | -837.07839879 | 67.07 |
| PySCF (GPU) | -837.07839879 | 29.74 |
| ORCA (CPU) | — | — |
| ORCA (GPU) | — | — |

### Single point, [(S)-ibuprofen](benchmarks/ibuprofen.xyz), HF/def2-TZVP, C-PCM (water)

ε = 78.3553. Pauli Effect and PySCF used iSWIG. Psi4 used ddX with the same radii and (ε − 1)/ε scaling.

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -652.77787950 | 54.29 |
| Pauli Effect (Auto) | -652.77787950 | 21.87 |
| Hartree | Timed out | 360 |
| Psi4 (CPU) | -652.77820051 | 62.75 |
| PySCF (CPU) | -652.77787950 | 151.94 |
| PySCF (GPU) | -652.77787950 | 13.17 |
| ORCA (CPU) | — | — |
| ORCA (GPU) | — | — |

### Geometry optimization, [chorismate](benchmarks/chorismate.xyz) (−2), r²SCAN-3c, gas phase

Same starting geometry as the single point. Pauli Effect used native FP64 and L-BFGS, Psi4 used OptKing and PySCF used geomeTRIC. Stopping criteria differ. Hartree’s optimizer requires in-core integrals (145.79 GiB estimated).

| Tool | Final energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -837.08621368 | 582.27 |
| Hartree | Failed | Failed |
| Psi4 (CPU) | -837.08638357 | 324.96 |
| PySCF (CPU) | Timed out | 900 |
| PySCF (GPU) | -837.08635960 | 578.65 |
| ORCA (CPU) | — | — |
| ORCA (GPU) | — | — |

### Single point, [water](benchmarks/water.xyz), PBE0/def2-SVP, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -76.27625821 | 1.03 |
| Pauli Effect (Auto) | -76.27625821 | 0.93 |
| Hartree | -76.27626038 | 0.10 |
| Psi4 (CPU) | -76.27626024 | 0.51 |
| PySCF (CPU) | -76.27626024 | 0.19 |
| PySCF (GPU) | -76.27626024 | 3.18 |
| ORCA (CPU) | — | — |
| ORCA (GPU) | — | — |

### Single point, [benzene](benchmarks/benzene.xyz), PBE0/def2-SVP, gas phase

| Tool | Energy (Eh) | Time (s) |
| --- | ---: | ---: |
| Pauli Effect | -231.80174149 | 1.42 |
| Pauli Effect (Auto) | -231.80174149 | 1.58 |
| Hartree | -231.80173928 | 0.71 |
| Psi4 (CPU) | -231.80173647 | 1.29 |
| PySCF (CPU) | -231.80173664 | 1.48 |
| PySCF (GPU) | -231.80173664 | 4.87 |
| ORCA (CPU) | — | — |
| ORCA (GPU) | — | — |


## Methods and basis sets supported

Pauli Effect supports single-point energies, analytic nuclear gradients, and geometry optimization for closed-shell singlets (multiplicity 1). The default is **r²SCAN-3c in vacuum**.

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

D3 and geometrical counterpoise (gCP) require `libs-dftd3.so`. D4 requires `libdftd4.so`. The default r²SCAN-3c requires both.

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

All bases use spherical Gaussian functions. The three fixed bases cover H–Kr. Only ωB97X-3c uses effective core potentials (B–Kr).

Density fitting with `def2-universal-jkfit` is on by default for the def2 and 3c bases. Set `Settings.density_fitting` to `false` for direct integrals. cc-pVDZ always uses direct integrals.

Implicit solvent (C-PCM or COSMO) further limits element coverage to H–Ca and Ni–Kr.

### SCF settings

The first geometry uses a superposition of atomic densities (`Guess::Atomic`). Set `Settings.guess` to `Guess::Core` for the core Hamiltonian guess. Optimization steps reuse the previous orbitals.

Native FP64 is the default. Set `Settings.math_mode` to `MathMode::Auto` to let cuEST accelerate early SCF iterations. The solver finishes in native FP64. `set_reference()` selects native FP64 throughout.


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
