//! Superposition of neutral atomic densities in the working basis.

use std::{
    collections::{HashMap, hash_map::Entry},
    sync::OnceLock,
};

use faer::{Col, Mat, Side, linalg::solvers::Solve};
use hartree::{BasisSet, basis::ContractedShell};
use serde::Deserialize;

use super::{System, gpu::OrbitalBasis};

// PySCF 2.15.1 spherical HF/def2-SVP. One radial orbital per occupied subshell.
#[derive(Deserialize)]
struct Subshell {
    l: u32,
    electrons: u32,
    coefficients: Vec<f64>,
}

// Same-center overlap of normalized contractions with equal l and m.
fn overlap(a: &ContractedShell, b: &ContractedShell) -> f64 {
    let mut value = 0.;
    for (&x, &cx) in a.exponents.iter().zip(&a.coefficients) {
        for (&y, &cy) in b.exponents.iter().zip(&b.coefficients) {
            value += cx * cy * (2. * (x * y).sqrt() / (x + y)).powf(a.l as f64 + 1.5);
        }
    }

    value
}

fn atom(z: u32, charge: u32, target: &[ContractedShell]) -> Option<Mat<f64>> {
    static SOURCE: OnceLock<Option<BasisSet>> = OnceLock::new();
    static ATOMS: OnceLock<Option<Vec<Vec<Subshell>>>> = OnceLock::new();

    let source = SOURCE
        .get_or_init(|| BasisSet::load("def2-SVP").ok())
        .as_ref()?
        .shells_for(z)?;
    let atoms = ATOMS
        .get_or_init(|| serde_json::from_str(include_str!("../resources/basis/sad-svp.json")).ok());
    let shells = atoms.as_ref()?.get(z as usize)?;

    // The vDZP core replaces complete s, p and d subshells.
    let core = match z - charge {
        0 => [0, 0, 0],
        2 => [1, 0, 0],
        10 => [2, 1, 0],
        28 => [3, 2, 1],
        _ => return None,
    };
    let mut n = 0;
    let offsets: Vec<_> = target
        .iter()
        .map(|s| {
            let start = n;
            n += (2 * s.l + 1) as usize;

            start
        })
        .collect();

    let mut columns = Vec::new();
    for (l, skip) in core.into_iter().enumerate() {
        let width = 2 * l + 1;
        let mut radial = shells
            .iter()
            .filter(|s| s.l as usize == l)
            .skip(skip)
            .peekable();
        if radial.peek().is_none() {
            continue;
        }

        let src: Vec<_> = source.iter().filter(|s| s.l as usize == l).collect();
        let rows: Vec<_> = (0..target.len())
            .filter(|&i| target[i].l as usize == l)
            .collect();
        let size = rows.len();
        if size == 0 {
            return None;
        }

        // Solve S(target, target) C = S(target, SVP) for this angular momentum.
        let s = Mat::from_fn(size, size, |i, j| {
            overlap(&target[rows[i]], &target[rows[j]])
        });
        let cross = Mat::from_fn(size, src.len(), |i, j| overlap(&target[rows[i]], src[j]));
        let projection = s.llt(Side::Lower).ok()?.solve(&cross);
        for shell in radial {
            if src.len() != shell.coefficients.len() {
                return None;
            }

            let c = &projection * Col::from_fn(src.len(), |i| shell.coefficients[i]);
            let norm = c.transpose() * (&s * &c);
            if !norm.is_finite() || norm < 1e-10 {
                return None;
            }

            // Split the population equally between spins and magnetic components.
            let scale = (shell.electrons as f64 / (2. * width as f64 * norm)).sqrt();
            for m in 0..width {
                let mut col = vec![0.; n];
                for (i, &row) in rows.iter().enumerate() {
                    col[offsets[row] + m] = scale * c[i];
                }
                columns.push(col);
            }
        }
    }

    Some(Mat::from_fn(n, columns.len(), |i, j| columns[j][i]))
}

/// Columns include the square root of the per-spin occupation.
pub(super) fn orbitals(system: &System, basis: &OrbitalBasis, n: usize) -> Option<Mat<f64>> {
    let mut blocks = HashMap::new();
    let mut cols = 0;
    for (&z, &charge) in system.numbers.iter().zip(&basis.charges) {
        let block = match blocks.entry(z) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => entry.insert(atom(z, charge, basis.orbitals.shells_for(z)?)?),
        };
        cols += block.ncols();
    }

    if cols < basis.occupied {
        return None;
    }

    let mut result = Mat::<f64>::zeros(n, cols);
    let (mut i, mut j) = (0, 0);
    for z in &system.numbers {
        let block = &blocks[z];
        result
            .submatrix_mut(i, j, block.nrows(), block.ncols())
            .copy_from(block);
        i += block.nrows();
        j += block.ncols();
    }

    Some(result)
}
