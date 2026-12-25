"""Regenerate sad-svp.json from Hartree's def2-svp.json with PySCF 2.15.1."""

import json
import sys
from pathlib import Path

from pyscf import gto
from pyscf.scf import atom_hf


def orbitals(z, shells):
    basis = []
    for shell in shells:
        (angular,) = shell["angular_momentum"]
        (coefficients,) = shell["coefficients"]
        primitives = zip(shell["exponents"], coefficients, strict=True)
        basis.append([angular, *[[float(a), float(c)] for a, c in primitives]])

    atom = gto.M(atom=[(z, (0, 0, 0))], basis=basis, spin=z % 2, verbose=0)
    solver = atom_hf.AtomHF1e(atom) if z == 1 else atom_hf.AtomSphAverageRHF(atom)
    solver.max_cycle = 200
    solver.kernel()
    if not solver.converged:
        raise ValueError(f"Atomic HF failed for Z={z}")

    # All magnetic components share one radial coefficient vector.
    occupied = []
    start = 0
    offsets = atom.ao_loc_nr()
    for angular in range(3):
        width = 2 * angular + 1
        rows = [offsets[i] for i in range(atom.nbas) if atom.bas_angular(i) == angular]
        end = start + width * len(rows)
        for j in range(start, end, width):
            count = round(float(solver.mo_occ[j]) * width)
            if count:
                coefficients = solver.mo_coeff[rows, j].round(10).tolist()
                occupied.append([angular, count, coefficients])

        start = end

    if sum(shell[1] for shell in occupied) != z:
        raise ValueError(f"Incorrect population for Z={z}")

    return occupied


if __name__ == "__main__":
    elements = json.loads(Path(sys.argv[1]).read_text())["elements"]
    atoms = [[]]
    for z in range(1, 37):
        atoms.append(orbitals(z, elements[str(z)]["electron_shells"]))

    rows = (json.dumps(atom, separators=(",", ":")) for atom in atoms)
    Path(__file__).with_name("sad-svp.json").write_text("[\n" + ",\n".join(rows) + "\n]\n")
