//! Central differences of analytic gradients and solute dipoles.

use std::io::{self, Write};

use hartree::{
    Atom, Element, Molecule,
    linalg::{Mat, symmetric_eigh_checked},
    props::{
        dipole::center_of_mass,
        frequencies::harmonic_frequencies,
        thermo::{ThermoResult, rrho_thermochemistry},
    },
};
use serde::{Deserialize, Serialize};

use crate::{BOHR_ANGSTROM, Energy, Iteration, Settings, System, scf};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct FrequencyOptions {
    /// Displace each Cartesian coordinate by ± this distance.
    pub step_bohr: f64,
    pub temperature_k: f64,
    /// Rotational symmetry number for ideal-gas thermochemistry.
    pub symmetry_number: u32,
}

impl Default for FrequencyOptions {
    fn default() -> Self {
        Self {
            step_bohr: 0.005,
            temperature_k: 298.15,
            symmetry_number: 1,
        }
    }
}

impl FrequencyOptions {
    pub(super) fn validate(self, system: &System) -> io::Result<()> {
        validate_step(system, self.step_bohr)?;

        if system.numbers.len() < 2 {
            return Err(io::Error::other("Vibrations require at least two atoms."));
        }

        if !self.temperature_k.is_finite() || self.temperature_k <= 0. || self.symmetry_number == 0
        {
            return Err(io::Error::other(
                "Enter a positive temperature and rotational symmetry number.",
            ));
        }

        Ok(())
    }
}

pub(super) fn validate_step(system: &System, step: f64) -> io::Result<()> {
    if !step.is_finite()
        || step <= 0.
        || !(2. * step).is_finite()
        || system
            .xyz
            .iter()
            .any(|&x| x + step == x || x - step == x || !(x.abs() + step).is_finite())
    {
        return Err(io::Error::other(
            "Enter a finite, positive Hessian displacement in bohr.",
        ));
    }

    Ok(())
}

/// Displacement 0 is the reference. Then +x, −x, +y, −y, +z, −z per atom.
pub struct HessianEvent {
    pub displacement: usize,
    pub total: usize,
    pub iteration: Iteration,
}

pub struct Hessian {
    pub energy: Energy,
    /// Reference gradient in Eh/bohr.
    pub gradient: Vec<f64>,
    /// Symmetric 3N × 3N Cartesian Hessian, row-major, Eh/bohr².
    pub matrix: Vec<f64>,
    /// One solute dipole derivative per Cartesian coordinate, D/bohr.
    pub dipole_derivatives: Vec<[f64; 3]>,
    /// Largest |Hᵢⱼ − Hⱼᵢ| before symmetrization, Eh/bohr².
    pub max_asymmetry: f64,
}

pub struct VibrationalMode {
    /// Negative for imaginary modes.
    pub frequency_cm1: f64,
    pub ir_intensity_km_mol: f64,
    /// Cartesian xyz triples with unit mass-weighted norm.
    pub displacements: Vec<f64>,
}

pub struct Vibrations {
    /// Excludes translations and rotations.
    pub modes: Vec<VibrationalMode>,
    /// Ideal gas at 1 atm. Imaginary modes are excluded.
    pub thermochemistry: ThermoResult,
}

/// Evaluate the reference and 6N displaced gradients sequentially on one GPU.
pub fn hessian(
    system: &System,
    settings: &Settings,
    step_bohr: f64,
    mut progress: impl FnMut(HessianEvent) -> io::Result<()>,
) -> io::Result<Hessian> {
    validate_step(system, step_bohr)?;

    let (energy, gradient) = scf::gradient(system, settings, |iteration| {
        progress(HessianEvent {
            displacement: 0,
            total: 2 * system.xyz.len(),
            iteration,
        })
    })?;

    hessian_from(energy, gradient, settings, step_bohr, progress)
}

pub(super) fn hessian_from(
    energy: Energy,
    gradient: Vec<f64>,
    settings: &Settings,
    step: f64,
    mut progress: impl FnMut(HessianEvent) -> io::Result<()>,
) -> io::Result<Hessian> {
    let reference = &energy.properties;
    let mut trial = reference.system.clone();
    let n = trial.xyz.len();
    let mut matrix = vec![0.; n * n];
    let mut dipole_derivatives = vec![[0.; 3]; n];

    for i in 0..n {
        // Start both signs from the same orbitals.
        let mut evaluate = |offset: f64, displacement| -> io::Result<_> {
            trial.xyz[i] = reference.system.xyz[i] + offset;
            let (e, g) = scf::gradient_from(&trial, settings, Some(reference), |iteration| {
                progress(HessianEvent {
                    displacement,
                    total: 2 * n,
                    iteration,
                })
            })?;

            Ok((g, e.properties.dipole_debye))
        };

        let (plus, mu_plus) = evaluate(step, 2 * i + 1)?;
        let (minus, mu_minus) = evaluate(-step, 2 * i + 2)?;
        trial.xyz[i] = reference.system.xyz[i];

        for j in 0..n {
            matrix[i * n + j] = (plus[j] - minus[j]) / (2. * step);
        }
        dipole_derivatives[i] = std::array::from_fn(|k| (mu_plus[k] - mu_minus[k]) / (2. * step));
    }

    let mut max_asymmetry = 0.0_f64;
    for i in 0..n {
        for j in 0..i {
            let a = i * n + j;
            let b = j * n + i;
            max_asymmetry = max_asymmetry.max((matrix[a] - matrix[b]).abs());
            matrix[a] = (matrix[a] + matrix[b]) * 0.5;
            matrix[b] = matrix[a];
        }
    }

    if !matrix
        .iter()
        .chain(dipole_derivatives.iter().flatten())
        .all(|x| x.is_finite())
    {
        return Err(io::Error::other("Nonfinite Hessian or dipole derivative."));
    }

    Ok(Hessian {
        energy,
        gradient,
        matrix,
        dipole_derivatives,
        max_asymmetry,
    })
}

/// Harmonic analysis at the supplied geometry. Optimize first for a minimum.
pub fn frequencies(
    system: &System,
    settings: &Settings,
    options: FrequencyOptions,
    progress: impl FnMut(HessianEvent) -> io::Result<()>,
) -> io::Result<(Hessian, Vibrations)> {
    options.validate(system)?;

    let h = hessian(system, settings, options.step_bohr, progress)?;
    let vibrations = h.vibrations(options.temperature_k, options.symmetry_number)?;

    Ok((h, vibrations))
}

impl Hessian {
    /// Reuse the Hessian at a different temperature or symmetry number.
    pub fn vibrations(&self, temperature_k: f64, symmetry_number: u32) -> io::Result<Vibrations> {
        let system = &self.energy.properties.system;
        let atoms = system
            .numbers
            .iter()
            .zip(system.xyz.as_chunks::<3>().0)
            .map(|(&z, &xyz)| {
                let element = Element::from_z(z).map_err(io::Error::other)?;

                Ok(Atom::new(element, xyz))
            })
            .collect::<io::Result<Vec<_>>>()?;
        let molecule = Molecule::new(atoms, system.charge, 1);

        analyze(
            molecule,
            &self.matrix,
            &self.dipole_derivatives,
            self.energy.total,
            temperature_k,
            symmetry_number,
        )
    }
}

// Match Hartree's linear-rotor cutoff. Tiny bends can otherwise project out a real mode.
fn rigid_modes(molecule: &mut Molecule) -> io::Result<usize> {
    let center = center_of_mass(molecule);
    let covariance = Mat::from_fn(3, 3, |i, j| {
        molecule
            .atoms
            .iter()
            .map(|a| a.element.mass() * (a.position[i] - center[i]) * (a.position[j] - center[j]))
            .sum()
    });
    let axes = symmetric_eigh_checked(&covariance).map_err(io::Error::other)?;
    if axes.values[0] + axes.values[1] >= 1e-4 {
        return Ok(6);
    }

    // Project the reference onto its principal axis in the original frame.
    let axis = axes.vectors.col(2);
    for atom in &mut molecule.atoms {
        let along: f64 = (0..3)
            .map(|k| (atom.position[k] - center[k]) * axis[k])
            .sum();
        atom.position = std::array::from_fn(|k| along * axis[k]);
    }

    Ok(5)
}

fn analyze(
    mut molecule: Molecule,
    matrix: &[f64],
    derivatives: &[[f64; 3]],
    energy: f64,
    temperature: f64,
    symmetry: u32,
) -> io::Result<Vibrations> {
    // (D/Å)²/amu to km/mol.
    const IR_FACTOR: f64 = 42.255;

    let n = 3 * molecule.len();
    if n < 6
        || matrix.len() != n * n
        || derivatives.len() != n
        || !matrix.iter().all(|x| x.is_finite())
        || !temperature.is_finite()
        || temperature <= 0.
        || symmetry == 0
    {
        return Err(io::Error::other("Invalid vibrational analysis inputs."));
    }

    let external = rigid_modes(&mut molecule)?;
    let mut spectrum = harmonic_frequencies(&molecule, matrix);
    let mut order: Vec<_> = (0..n).collect();
    let freq = &spectrum.frequencies_cm1;

    // Move projected modes ahead of any imaginary vibrations for Hartree's RRHO routine.
    order.sort_by(|&i, &j| freq[i].abs().total_cmp(&freq[j].abs()));
    order.drain(..external);
    order.sort_unstable();

    let mut modes = Vec::with_capacity(order.len());
    for j in order {
        let mut moment = [0.; 3];
        let mut displacements = Vec::with_capacity(n);
        for (i, derivative) in derivatives.iter().enumerate() {
            let dx = spectrum.normal_modes[i * n + j] / molecule.atoms[i / 3].element.mass().sqrt();
            displacements.push(dx);
            for k in 0..3 {
                moment[k] += dx * derivative[k] / BOHR_ANGSTROM;
            }
        }

        let intensity = IR_FACTOR * moment.iter().map(|v| v * v).sum::<f64>();
        if !freq[j].is_finite() || !intensity.is_finite() {
            return Err(io::Error::other("Nonfinite frequency or IR intensity."));
        }

        modes.push(VibrationalMode {
            frequency_cm1: freq[j],
            ir_intensity_km_mol: intensity,
            displacements,
        });
    }

    spectrum.frequencies_cm1.fill(0.);
    for (f, mode) in spectrum.frequencies_cm1[external..].iter_mut().zip(&modes) {
        *f = mode.frequency_cm1;
    }

    let thermochemistry =
        rrho_thermochemistry(&molecule, &spectrum, energy, temperature, symmetry, 1);
    if ![
        thermochemistry.zpe,
        thermochemistry.enthalpy,
        thermochemistry.gibbs,
        thermochemistry.gibbs_qrrho,
    ]
    .iter()
    .all(|v| v.is_finite())
    {
        return Err(io::Error::other("Nonfinite thermochemistry."));
    }

    Ok(Vibrations {
        modes,
        thermochemistry,
    })
}

impl Vibrations {
    /// ORCA-style Hessian with Cartesian mode columns and IR intensities.
    pub(super) fn write_hess(&self, h: &Hessian, mut out: impl Write) -> io::Result<()> {
        fn matrix(
            out: &mut impl Write,
            n: usize,
            value: impl Fn(usize, usize) -> f64,
        ) -> io::Result<()> {
            for start in (0..n).step_by(5) {
                let columns = start..(start + 5).min(n);
                write!(out, "     ")?;
                for j in columns.clone() {
                    write!(out, " {j:21}")?;
                }
                writeln!(out)?;
                for i in 0..n {
                    write!(out, "{i:5}")?;
                    for j in columns.clone() {
                        write!(out, " {:21.14e}", value(i, j))?;
                    }
                    writeln!(out)?;
                }
            }

            Ok(())
        }

        let system = &h.energy.properties.system;
        let n = system.xyz.len();
        let external = n - self.modes.len();
        writeln!(out, "$hessian\n{n}")?;
        matrix(&mut out, n, |i, j| h.matrix[i * n + j])?;

        writeln!(out, "\n$vibrational_frequencies\n{n}")?;
        for i in 0..external {
            writeln!(out, "{i} 0.0")?;
        }
        for (i, mode) in self.modes.iter().enumerate() {
            writeln!(out, "{} {:.10}", external + i, mode.frequency_cm1)?;
        }

        writeln!(out, "\n$normal_modes\n{n} {n}")?;
        matrix(&mut out, n, |i, j| {
            if j < external {
                0.
            } else {
                self.modes[j - external].displacements[i]
            }
        })?;

        writeln!(out, "\n$atoms\n{}", system.numbers.len())?;
        for (&number, [x, y, z]) in system.numbers.iter().zip(system.xyz.as_chunks::<3>().0) {
            let el = Element::from_z(number).map_err(io::Error::other)?;
            writeln!(out, "{} {} {x:.14} {y:.14} {z:.14}", el.symbol(), el.mass())?;
        }

        writeln!(out, "\n$ir_spectrum\n{n}")?;
        for _ in 0..external {
            writeln!(out, "0.0 0.0")?;
        }
        for mode in &self.modes {
            writeln!(
                out,
                "{:.10} {:.10}",
                mode.frequency_cm1, mode.ir_intensity_km_mol
            )?;
        }

        writeln!(out, "\n$end")
    }
}
