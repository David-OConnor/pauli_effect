//! File output for a single calculation.

use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    time::Instant,
};

use hartree::core::units::HARTREE_TO_EV;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::{
    FrequencyOptions, Hessian, Iteration, Method, Optimization, OptimizationEvent, Settings,
    Solvation, System, frequencies,
};

pub const OUTPUT: &str = "cuest.out";
pub const MOLDEN: &str = "cuest.molden";
pub const GRADIENT: &str = "gradient.csv";
pub const HESSIAN: &str = "hessian.csv";
pub const MODES: &str = "cuest.hess";
pub const TRAJECTORY: &str = "trajectory.xyz";
pub const OPTIMIZED: &str = "optimized.xyz";
pub const LAST: &str = "last.xyz";

/// Calculation requested by a JSON job.
#[derive(Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub enum Task {
    #[default]
    SinglePoint,
    Gradient,
    Optimize,
    /// Cartesian force constants in hessian.csv, Eh/bohr².
    Hessian,
    /// Also write normal modes and IR intensities to cuest.hess.
    Frequencies,
    /// Skip frequencies if the geometry fails to converge.
    OptimizeFrequencies,
}

impl Task {
    pub fn name(self) -> &'static str {
        match self {
            Self::SinglePoint => "Single point",
            Self::Gradient => "Analytical gradient",
            Self::Optimize => "Geometry optimization",
            Self::Hessian => "Numerical Hessian",
            Self::Frequencies => "Vibrational frequencies",
            Self::OptimizeFrequencies => "Optimize, then frequencies",
        }
    }

    pub fn optimizes(self) -> bool {
        matches!(self, Self::Optimize | Self::OptimizeFrequencies)
    }

    pub fn frequencies(self) -> bool {
        matches!(self, Self::Frequencies | Self::OptimizeFrequencies)
    }

    pub fn hessian(self) -> bool {
        self == Self::Hessian || self.frequencies()
    }
}

/// Atomic numbers and coordinates in Å.
#[derive(Serialize, Deserialize)]
pub struct Job {
    pub atoms: Vec<(u32, [f64; 3])>,
    pub charge: i32,
    pub multiplicity: u32,
    pub settings: Settings,
    pub task: Task,
    #[serde(default)]
    pub optimization: Optimization,
    #[serde(default)]
    pub frequencies: FrequencyOptions,
}

impl Job {
    pub fn system(&self) -> io::Result<System> {
        if self.task.optimizes() {
            self.optimization.validate()?;
        }

        let system = System::new(&self.atoms, self.charge, self.multiplicity)?;
        system.validate(&self.settings)?;
        if self.task.frequencies() {
            self.frequencies.validate(&system)?;
        } else if self.task == Task::Hessian {
            frequencies::validate_step(&system, self.frequencies.step_bohr)?;
        }

        Ok(system)
    }
}

fn frame(
    out: &mut File,
    system: &System,
    elements: &[&str],
    step: u32,
    energy: f64,
) -> io::Result<()> {
    writeln!(
        out,
        "{}\ncuEST step {step}   {energy:.12} Eh",
        elements.len()
    )?;
    for (el, [x, y, z]) in elements.iter().zip(system.positions_angstrom()) {
        writeln!(out, "{el} {x:.12} {y:.12} {z:.12}")?;
    }

    Ok(())
}

fn gradient_norms(g: &[f64]) -> (f64, f64) {
    let max = g.iter().map(|v| v.abs()).fold(0.0, f64::max);
    let rms = (g.iter().map(|v| v * v).sum::<f64>() / g.len() as f64).sqrt();

    (max, rms)
}

fn save_hessian(h: &Hessian, job: &Job, dir: &Path, log: &mut File) -> io::Result<Value> {
    let n = h.gradient.len();
    let mut csv = BufWriter::new(File::create(dir.join(HESSIAN))?);
    for row in h.matrix.chunks_exact(n) {
        for (i, value) in row.iter().enumerate() {
            if i != 0 {
                write!(csv, ",")?;
            }
            write!(csv, "{value:.14e}")?;
        }
        writeln!(csv)?;
    }
    csv.flush()?;

    let options = job.frequencies;
    writeln!(
        log,
        "\n{n} × {n} Cartesian Hessian (Eh/bohr²)   max |Hᵢⱼ − Hⱼᵢ| {:.3e}",
        h.max_asymmetry
    )?;
    let mut details = json!({
        "hessian_step_bohr": options.step_bohr,
        "hessian_max_asymmetry": h.max_asymmetry,
        "hessian_file": HESSIAN,
        "displacements": 2 * n,
    });
    if !job.task.frequencies() {
        return Ok(details);
    }

    let vibrations = h.vibrations(options.temperature_k, options.symmetry_number)?;
    let mut out = BufWriter::new(File::create(dir.join(MODES))?);
    vibrations.write_hess(h, &mut out)?;
    out.flush()?;

    let (max, rms) = gradient_norms(&h.gradient);
    let limit = Optimization::default().max_gradient;
    if max > limit || rms > limit * (2. / 3.) {
        let warning =
            "Large reference gradient. Optimize the geometry before interpreting the modes.";
        writeln!(log, "{warning}")?;
        details["warnings"] = json!([warning]);
    }

    writeln!(log, "\nMode   Frequency (cm⁻¹)   IR (km/mol)")?;
    let mut modes = Vec::new();
    for (i, mode) in vibrations.modes.iter().enumerate() {
        let index = n - vibrations.modes.len() + i;
        let f = mode.frequency_cm1;
        let ir = mode.ir_intensity_km_mol;
        writeln!(log, "{index:4} {f:18.5} {ir:13.5}")?;
        modes.push(json!({
            "mode": index, "frequency_cm1": f, "imaginary": f < 0.,
            "ir_intensity_km_mol": ir,
        }));
    }
    details["vibrational_modes"] = Value::Array(modes);
    details["modes_file"] = json!(MODES);

    let t = &vibrations.thermochemistry;
    writeln!(
        log,
        "\nIdeal gas   {} K   1 atm   symmetry number {}   real modes only",
        t.temperature, t.symmetry_number
    )?;
    writeln!(
        log,
        "ZPE {:.10} Eh   H {:.10} Eh   G (RRHO) {:.10} Eh   G (quasi-RRHO) {:.10} Eh",
        t.zpe, t.enthalpy, t.gibbs, t.gibbs_qrrho
    )?;
    details["temperature_k"] = json!(t.temperature);
    details["symmetry_number"] = json!(t.symmetry_number);
    details["zpe_hartree"] = json!(t.zpe);
    details["enthalpy_hartree"] = json!(t.enthalpy);
    details["gibbs_hartree"] = json!(t.gibbs);
    details["gibbs_qrrho_hartree"] = json!(t.gibbs_qrrho);

    Ok(details)
}

/// Write the log, orbitals and requested geometry files. Return the numeric results.
pub fn run(
    params: &Job,
    directory: &Path,
    progress: impl Fn(&str) -> io::Result<()>,
) -> io::Result<Value> {
    let system = params.system()?;

    let settings = &params.settings;
    let method = settings.method.name();
    let dft = settings.method != Method::Rhf;
    let solvent = (settings.solvation != Solvation::Vacuum).then(|| {
        let name = hartree::solv::SOLVENTS
            .iter()
            .find(|(_, eps)| *eps == settings.dielectric)
            .map_or("custom", |(name, _)| *name);

        format!(
            "{} · {name} (ε = {})",
            settings.solvation.name(),
            settings.dielectric
        )
    });
    let basis = settings.basis_name();
    let auxiliary = settings.auxiliary_basis();
    let (radial, angular) = settings.grid.points();
    let pruning = if settings.prune_grid {
        "NWChem pruning"
    } else {
        "unpruned"
    };

    let mut log = File::create(directory.join(OUTPUT))?;
    writeln!(
        log,
        "cuEST 0.3   {method}/{basis}   {}   charge {}   singlet",
        settings.math_mode.name(),
        params.charge
    )?;
    match auxiliary {
        Some(name) => writeln!(log, "Density fitting   {name}")?,
        None => writeln!(log, "Direct integrals")?,
    }
    if let Some(correction) = settings.method.correction() {
        writeln!(log, "Corrections   {correction}")?;
    }
    if settings.method.vv10() {
        writeln!(log, "Self-consistent VV10")?;
    }
    if dft {
        writeln!(
            log,
            "RKS   Mura–Knowles × Lebedev {radial} × {angular}   {pruning}   Stratmann partition"
        )?;
    }
    if let Some(label) = &solvent {
        writeln!(log, "{label}   self-consistent electrostatics")?;
        writeln!(
            log,
            "iSWIG   302 Lebedev points per atom   1.2 × modified Bondi (H 1.10 Å)"
        )?;
    }
    writeln!(log, "{}", params.task.name())?;

    progress("Preparing cuEST plans and integrals")?;
    let start = Instant::now();
    let scf = |log: &mut File, it: Iteration, prefix: &str| -> io::Result<()> {
        if it.step == 1 {
            writeln!(log, "Step          Energy (Eh)       ΔE (Eh)     Residual")?;
        }

        let delta = it.delta.map_or_else(|| "—".into(), |d| format!("{d:.3e}"));
        writeln!(
            log,
            "{:4} {:20.12} {delta:>13} {:12.3e}",
            it.step, it.energy, it.residual
        )?;
        progress(&format!(
            "{prefix}SCF {}/{}  ·  {:.10} Eh  ·  residual {:.2e}",
            it.step, settings.max_iterations, it.energy, it.residual
        ))
    };
    let mut optimization = None;
    let mut analysis = json!({});
    let result = match params.task {
        Task::SinglePoint => {
            crate::solve(&system, settings, |it| scf(&mut log, it, "")).map(|energy| (energy, None))
        }
        Task::Gradient | Task::Hessian | Task::Frequencies => {
            crate::gradient(&system, settings, |it| scf(&mut log, it, ""))
                .map(|(energy, g)| (energy, Some(g)))
        }
        Task::Optimize | Task::OptimizeFrequencies => {
            let mut trajectory = File::create(directory.join(TRAJECTORY))?;
            let options = params.optimization;
            writeln!(
                log,
                "Cartesian L-BFGS   max steps {}   max |g| {:.3e}   RMS {:.3e} Eh/bohr",
                options.max_steps,
                options.max_gradient,
                options.max_gradient * 2.0 / 3.0
            )?;
            crate::optimize(&system, settings, options, |event| match event {
                OptimizationEvent::Scf {
                    step,
                    trial,
                    iteration,
                } => {
                    if iteration.step == 1 {
                        writeln!(log, "\nGeometry {step}   trial {trial}")?;
                    }

                    let prefix = format!("Geometry {step}/{} · ", options.max_steps);

                    scf(&mut log, iteration, &prefix)
                }
                OptimizationEvent::Accepted {
                    step,
                    energy,
                    gradient,
                } => {
                    let (max, rms) = gradient_norms(gradient);
                    writeln!(
                        log,
                        "Accepted {step}   {:.12} Eh   max |g| {max:.6e}   RMS {rms:.6e} Eh/bohr",
                        energy.total
                    )?;
                    let p = &energy.properties;

                    frame(&mut trajectory, &p.system, &p.elements, step, energy.total)
                }
            })
            .map(|minimum| {
                optimization = Some((minimum.steps, minimum.initial_energy, minimum.converged));

                (minimum.energy, Some(minimum.gradient))
            })
        }
    }
    .and_then(|(energy, gradient)| {
        if !params.task.hessian() {
            return Ok((energy, gradient));
        }

        if optimization.is_some_and(|(_, _, converged)| !converged) {
            let warning = "Skipped frequencies because the geometry did not converge.";
            writeln!(log, "{warning}")?;
            analysis["warnings"] = json!([warning]);

            return Ok((energy, gradient));
        }

        let step = params.frequencies.step_bohr;
        writeln!(
            log,
            "\nCartesian Hessian   central differences ±{step} bohr"
        )?;
        let h = frequencies::hessian_from(
            energy,
            gradient.ok_or_else(|| io::Error::other("Missing reference gradient."))?,
            settings,
            step,
            |event| {
                let i = event.displacement;
                let prefix = format!("Displacement {i}/{} · ", event.total);
                if event.iteration.step == 1 {
                    let axis = ["+x", "−x", "+y", "−y", "+z", "−z"][(i - 1) % 6];
                    writeln!(log, "\n{prefix}atom {} {axis}", (i - 1) / 6 + 1)?;
                }

                scf(&mut log, event.iteration, &prefix)
            },
        )?;

        progress("Saving Hessian")?;
        analysis = save_hessian(&h, params, directory, &mut log)?;

        Ok((h.energy, Some(h.gradient)))
    });
    let seconds = start.elapsed().as_secs_f64();
    let (energy, gradient) = match result {
        Ok(result) => result,
        Err(error) => {
            writeln!(log, "{error}")?;

            return Err(io::Error::new(
                error.kind(),
                format!("{error}\nRun files: {}", directory.display()),
            ));
        }
    };

    writeln!(log, "\nNuclear repulsion   {:20.12} Eh", energy.nuclear)?;
    writeln!(log, "One-electron        {:20.12} Eh", energy.one_electron)?;
    writeln!(log, "Coulomb             {:20.12} Eh", energy.coulomb)?;
    writeln!(
        log,
        "Exact exchange      {:20.12} Eh",
        energy.exact_exchange
    )?;
    if dft {
        writeln!(log, "Grid XC             {:20.12} Eh", energy.xc)?;
    }
    if settings.method.vv10() {
        writeln!(log, "Nonlocal VV10       {:20.12} Eh", energy.vv10)?;
    }
    if settings.method.correction().is_some() {
        writeln!(log, "Dispersion          {:20.12} Eh", energy.dispersion)?;
    }
    if settings.method.gcp() {
        writeln!(log, "gCP                 {:20.12} Eh", energy.gcp)?;
    }
    if solvent.is_some() {
        writeln!(log, "PCM dielectric      {:20.12} Eh", energy.pcm)?;
    }
    writeln!(log, "Total energy        {:20.12} Eh", energy.total)?;
    writeln!(
        log,
        "{} basis functions, {} iterations, {seconds:.3} s",
        energy.basis_functions, energy.iterations
    )?;
    writeln!(log, "J/K {:.3} s", energy.jk_seconds)?;
    if dft {
        writeln!(
            log,
            "{} grid points   XC {:.3} s",
            energy.grid_points, energy.xc_seconds
        )?;
    }

    progress("Saving orbitals and density coefficients")?;
    let properties = &energy.properties;
    let mut molden = BufWriter::new(File::create(directory.join(MOLDEN))?);
    properties.write_molden(&mut molden)?;
    molden.flush()?;

    let dipole = properties.dipole_magnitude();
    let [x, y, z] = properties.dipole_debye;
    writeln!(
        log,
        "\nSolute dipole (D) at coordinate origin   X {x:.7}   Y {y:.7}   Z {z:.7}   Total {dipole:.7}"
    )?;
    writeln!(log, "\nAtom        Mulliken      Löwdin (e)")?;
    for (i, element) in properties.elements.iter().enumerate() {
        writeln!(
            log,
            "{:4} {element:2} {:12.7} {:12.7}",
            i + 1,
            properties.mulliken[i],
            properties.lowdin[i]
        )?;
    }

    let occupied = properties.occupied;
    let homo = properties.orbital_energies[occupied - 1] * HARTREE_TO_EV;
    let lumo = properties
        .orbital_energies
        .get(occupied)
        .map(|e| e * HARTREE_TO_EV);
    if let Some(lumo) = lumo {
        writeln!(
            log,
            "\nHOMO {homo:.6} eV   LUMO {lumo:.6} eV   Gap {:.6} eV",
            lumo - homo
        )?;
    }
    if settings.method == Method::Wb97x3c {
        writeln!(
            log,
            "Orbitals and density exclude electrons represented by core potentials."
        )?;
    }

    writeln!(log, "\nOrbital   Occupation   Energy (Eh)")?;
    let mut orbitals = Vec::with_capacity(properties.orbital_energies.len());
    for (i, &e) in properties.orbital_energies.iter().enumerate() {
        let occupation = if i < occupied { 2 } else { 0 };
        writeln!(log, "{:7}   {occupation:10}   {e:.12}", i + 1)?;
        orbitals.push(json!({"index": i + 1, "occupation": occupation, "energy_hartree": e}));
    }

    let mut details = json!({
        "summary": {
            "task": params.task.name(), "method": method, "basis": basis,
            "math_mode": settings.math_mode.name(),
            "correction": settings.method.correction(), "vv10": settings.method.vv10(),
            "density_fitting": auxiliary.is_some(), "auxiliary_basis": auxiliary,
            "charge": params.charge, "multiplicity": params.multiplicity,
            "solvation": solvent,
        },
        "energy_hartree": energy.total,
        "orbital_energies": orbitals,
        "homo_ev": homo, "lumo_ev": lumo,
        "dipole_debye": dipole,
        "dipole_xyz_debye": properties.dipole_debye,
        "charges": {
            "Mulliken": { "elements": properties.elements, "values": properties.mulliken },
            "Löwdin": { "elements": properties.elements, "values": properties.lowdin },
        },
        "scf": energy,
        "elapsed_seconds": seconds,
        "grid": dft.then_some((radial, angular)),
        "prune_grid": dft && settings.prune_grid,
    });

    if let (Value::Object(fields), Value::Object(extra)) = (&mut details, analysis) {
        fields.extend(extra);
    }

    if let Some(g) = gradient {
        let (max, rms) = gradient_norms(&g);
        let rows: Vec<_> = g.chunks_exact(3).collect();
        let mut csv = BufWriter::new(File::create(directory.join(GRADIENT))?);
        writeln!(
            csv,
            "atom,element,x_Eh_per_bohr,y_Eh_per_bohr,z_Eh_per_bohr"
        )?;
        writeln!(
            log,
            "\nCartesian energy gradient (Eh/bohr)\nAtom             X               Y               Z"
        )?;
        for (i, (el, row)) in properties.elements.iter().zip(&rows).enumerate() {
            writeln!(
                csv,
                "{},{el},{:.14e},{:.14e},{:.14e}",
                i + 1,
                row[0],
                row[1],
                row[2]
            )?;
            writeln!(
                log,
                "{:4} {el:2} {:15.10} {:15.10} {:15.10}",
                i + 1,
                row[0],
                row[1],
                row[2]
            )?;
        }
        csv.flush()?;
        writeln!(log, "Max |g| {max:.6e}   RMS {rms:.6e} Eh/bohr")?;
        details["gradient_hartree_per_bohr"] = json!(rows);
        details["max_gradient"] = json!(max);
        details["rms_gradient"] = json!(rms);
    }

    if let Some((steps, initial, converged)) = optimization {
        let path = directory.join(if converged { OPTIMIZED } else { LAST });
        frame(
            &mut File::create(&path)?,
            &properties.system,
            &properties.elements,
            steps,
            energy.total,
        )?;
        details["initial_energy_hartree"] = json!(initial);
        details["optimization_steps"] = json!(steps);
        details["optimization_converged"] = json!(converged);
        if converged {
            writeln!(log, "Geometry converged in {steps} steps.")?;
        } else {
            writeln!(
                log,
                "Step limit reached after {steps} steps. Geometry did not converge."
            )?;
        }
    }

    Ok(details)
}
