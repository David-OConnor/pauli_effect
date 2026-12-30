//! Restricted Hartree–Fock and Kohn–Sham DFT for closed-shell singlets on NVIDIA GPUs.
//! The SCF solver uses cuEST for molecular integrals and exchange-correlation terms.
//!
//! Build a [`System`] from atomic numbers and coordinates in Å. Use [`solve`] for a single
//! point, [`gradient`] for nuclear derivatives, or [`optimize`] to relax the geometry.
//! Use [`hessian`] for force constants or [`frequencies`] for harmonic modes.
//! Energies are in hartree and gradients in hartree/bohr.
//!
//! Calculations require Linux, CUDA 13 and cuEST 0.3. The default r²SCAN-3c method
//! also loads `libdftd4.so` for dispersion and `libs-dftd3.so` for gCP.

mod dispersion;
mod ffi;
mod frequencies;
mod gpu;
mod grid;
pub mod job;
mod method;
mod optimize;
mod properties;
mod sad;
mod scf;

use std::io;

pub use frequencies::{
    FrequencyOptions, Hessian, HessianEvent, VibrationalMode, Vibrations, frequencies, hessian,
};
pub use grid::Grid;
pub use method::Method;
pub use optimize::{Minimum, Optimization, OptimizationEvent, optimize};
pub use properties::Properties;
pub use scf::{Energy, Iteration, gradient, solve};
use serde::{Deserialize, Serialize};

const BOHR_ANGSTROM: f64 = 0.529_177_210_92;

/// Relative permittivity of water, matching Hartree's solvent table.
const fn water_epsilon() -> f64 {
    78.3553
}

/// Gaussian basis functions used to represent molecular orbitals in both HF and DFT.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Basis {
    #[default]
    Svp,
    Tzvp,
    Tzvpp,
    CcPvdz,
    Svpd,
    Tzvpd,
    Tzvppd,
}

impl Basis {
    pub fn name(self) -> &'static str {
        match self {
            Self::Svp => "def2-SVP",
            Self::Tzvp => "def2-TZVP",
            Self::Tzvpp => "def2-TZVPP",
            Self::CcPvdz => "cc-pVDZ",
            Self::Svpd => "def2-SVPD",
            Self::Tzvpd => "def2-TZVPD",
            Self::Tzvppd => "def2-TZVPPD",
        }
    }

    pub fn fitting_basis(self) -> Option<&'static str> {
        match self {
            Self::Svp | Self::Tzvp | Self::Tzvpp | Self::Svpd | Self::Tzvpd | Self::Tzvppd => {
                Some("def2-universal-jkfit")
            }
            Self::CcPvdz => None,
        }
    }
}

/// GPU arithmetic used by cuEST. Pauli Effect stores SCF matrices as `f64` in both modes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum MathMode {
    /// Let cuEST choose native FP64, mixed precision or FP64 emulation per GPU and operation.
    /// Some matrix products can use [fixed-point arithmetic](https://docs.nvidia.com/cuda/cuest/0.3.0/gemm_emulation.html).
    /// PCM and VV10 kernels can use [pairs of FP32 values](https://docs.nvidia.com/cuda/cuest/0.3.0/scalar_emulation.html)
    /// with about 14 decimal digits of precision and the FP32 exponent range.
    ///
    /// At each geometry, switch to native FP64 for the remaining SCF iterations and gradient once the residual norm drops below `1e-4`.
    Auto,
    /// Use native FP64 throughout. Disables cuEST mixed precision and emulation. Default for new and legacy settings.
    #[default]
    NativeFp64,
}

impl MathMode {
    pub fn name(self) -> &'static str {
        match self {
            Self::Auto => "Auto (mixed precision)",
            Self::NativeFp64 => "Native FP64",
        }
    }
}

/// Initial orbitals for the first geometry.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Guess {
    /// Natural orbitals of a superposition of atomic densities.
    #[default]
    Atomic,
    /// Eigenvectors of the core Hamiltonian.
    Core,
}

/// Gas phase or an implicit solvent modeled as a dielectric continuum.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Solvation {
    #[default]
    Vacuum,
    /// Conductor-like polarizable continuum model.
    Cpcm,
    /// Conductor-like screening model with a different dielectric scaling factor.
    Cosmo,
}

impl Solvation {
    pub fn name(self) -> &'static str {
        match self {
            Self::Vacuum => "Gas phase",
            Self::Cpcm => "C-PCM",
            Self::Cosmo => "COSMO",
        }
    }
}

/// Method, basis, solvent, integration grid and numerical options for the SCF solver.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Settings {
    pub method: Method,
    pub basis: Basis,
    #[serde(default)]
    pub solvation: Solvation,
    /// Relative permittivity of the solvent. Defaults to water and is ignored in vacuum.
    #[serde(default = "water_epsilon")]
    pub dielectric: f64,
    /// Use fitting where available. Older saved runs always used direct integrals.
    #[serde(default)]
    pub density_fitting: bool,
    #[serde(default)]
    pub math_mode: MathMode,
    #[serde(default)]
    pub guess: Guess,
    pub grid: Grid,
    #[serde(default)]
    pub prune_grid: bool,
    pub max_iterations: u32,
}

impl Settings {
    pub fn set_interactive(&mut self) {
        let defaults = Self::default();
        self.density_fitting = defaults.density_fitting;
        self.math_mode = defaults.math_mode;
        self.prune_grid = defaults.prune_grid;
        self.grid = defaults.grid;
    }

    pub fn set_reference(&mut self) {
        self.density_fitting = false;
        self.math_mode = MathMode::NativeFp64;
        self.prune_grid = false;
        self.grid = Grid::Fine;
    }

    pub fn basis_name(&self) -> &'static str {
        self.method
            .fixed_basis()
            .unwrap_or_else(|| self.basis.name())
    }

    pub fn fitting_basis(&self) -> Option<&'static str> {
        if self.method.fixed_basis().is_some() {
            return Some("def2-universal-jkfit");
        }

        self.basis.fitting_basis()
    }

    pub fn auxiliary_basis(&self) -> Option<&'static str> {
        self.fitting_basis().filter(|_| self.density_fitting)
    }
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            method: Method::default(),
            basis: Basis::default(),
            solvation: Solvation::Vacuum,
            dielectric: water_epsilon(),
            density_fitting: true,
            math_mode: MathMode::NativeFp64,
            guess: Guess::Atomic,
            grid: Grid::default(),
            prune_grid: true,
            max_iterations: 100,
        }
    }
}

/// Atomic numbers, coordinates, net charge and electron pair count for a closed-shell molecule.
#[derive(Clone, Debug)]
pub struct System {
    numbers: Vec<u32>,
    /// Consecutive x, y, z triples in bohr.
    xyz: Vec<f64>,
    charge: i32,
    occupied: usize,
}

impl System {
    pub fn positions_angstrom(&self) -> impl Iterator<Item = [f64; 3]> + '_ {
        self.xyz
            .chunks_exact(3)
            .map(|p| [p[0], p[1], p[2]].map(|v| v * BOHR_ANGSTROM))
    }

    pub fn validate(&self, settings: &Settings) -> io::Result<()> {
        self.validate_method(settings.method)?;

        if settings.solvation != Solvation::Vacuum {
            if !settings.dielectric.is_finite() || settings.dielectric <= 1.0 {
                return Err(io::Error::other(
                    "The solvent dielectric constant must exceed 1.",
                ));
            }

            for &z in &self.numbers {
                gpu::cavity_radius(z)?;
            }
        }

        Ok(())
    }

    /// Takes atomic numbers and positions in Å, net charge and spin multiplicity.
    /// Restricted orbitals hold pairs of electrons, so only singlets (multiplicity 1)
    /// with a positive, even electron count are supported.
    pub fn new(atoms: &[(u32, [f64; 3])], charge: i32, multiplicity: u32) -> io::Result<Self> {
        if atoms.is_empty() {
            return Err(io::Error::other("Enter a geometry."));
        }

        let electrons = atoms.iter().map(|(z, _)| i64::from(*z)).sum::<i64>() - i64::from(charge);
        if multiplicity != 1 || electrons <= 0 || electrons % 2 != 0 {
            return Err(io::Error::other(
                "cuEST currently supports closed-shell singlets with a positive, even electron count.",
            ));
        }

        let mut numbers = Vec::with_capacity(atoms.len());
        let mut xyz = Vec::with_capacity(3 * atoms.len());
        for &(z, pos) in atoms {
            if !(1..=118).contains(&z) || !pos.iter().all(|x| x.is_finite()) {
                return Err(io::Error::other("Invalid atomic number or position."));
            }

            numbers.push(z);
            // Converts from Å to bohr.
            xyz.extend(pos.map(|x| x / BOHR_ANGSTROM));
        }

        Ok(Self {
            numbers,
            xyz,
            charge,
            occupied: (electrons / 2) as usize,
        })
    }

    /// Coulomb repulsion between nuclei at fixed positions.
    fn nuclear_repulsion(
        &self,
        charges: &[u32],
        mut gradient: Option<&mut [f64]>,
    ) -> io::Result<f64> {
        let mut total = 0.;

        for (i, a) in self.xyz.chunks_exact(3).enumerate() {
            for (j, b) in self.xyz.chunks_exact(3).take(i).enumerate() {
                let r = a
                    .iter()
                    .zip(b)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt();

                if !r.is_finite() || r < 1e-8 {
                    return Err(io::Error::other(format!(
                        "Invalid distance between atoms {} and {}.",
                        j + 1,
                        i + 1
                    )));
                }

                let pair = f64::from(charges[i]) * f64::from(charges[j]) / r;
                total += pair;

                if let Some(g) = gradient.as_deref_mut() {
                    for axis in 0..3 {
                        let value = pair * (b[axis] - a[axis]) / (r * r);
                        g[3 * i + axis] += value;
                        g[3 * j + axis] -= value;
                    }
                }
            }
        }

        Ok(total)
    }
}
