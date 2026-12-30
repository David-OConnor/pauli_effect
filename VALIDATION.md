# Energy, gradient and timing checks

Pauli Effect 0.1.0 in release mode on an RTX 4080 (16 GB), cuEST 0.3.0, WSL 2, Ubuntu 26.04. ORCA 7.0.0 ran on Windows. PySCF 2.15.1 ran in WSL. All systems were closed-shell singlets.

## Independent references

Pauli Effect used the `set_reference()` settings with direct integrals, native FP64 and an unpruned 99 × 590 DFT grid. ORCA used `NoRI VeryTightSCF DefGrid3 EnGrad`. PySCF used an SCF threshold of 1e-12, an unpruned Mura–Knowles 99 × 590 grid for PBE0 and grid response for its gradient. DFT quadrature differs between programs. C-PCM used iSWIG, 302 points per atom and ε = 78.3553.

E is the Pauli Effect total energy. ΔE is the absolute energy difference in hartree. Δg is the largest absolute difference over all Cartesian gradient components in hartree/bohr. A dash means no comparison.

| System and method | E | ORCA ΔE | ORCA Δg | PySCF ΔE | PySCF Δg |
| --- | ---: | ---: | ---: | ---: | ---: |
| Water, RHF/def2-SVP | -75.96100895758 | 3.42e-10 | 6.14e-8 | 6.89e-12 | 4.57e-9 |
| Water, RHF/cc-pVDZ | -76.02679364491 | 2.56e-10 | 1.02e-7 | 6.90e-11 | 2.94e-9 |
| OH⁻, RHF/def2-SVPD | -75.32607069945 | 5.84e-10 | 7.25e-8 | 2.81e-12 | 1.15e-8 |
| OH⁻, RHF/def2-TZVPD | -75.41151285210 | 5.88e-10 | 4.38e-8 | 6.54e-13 | 2.79e-9 |
| OH⁻, RHF/def2-TZVPPD | -75.41266723753 | 6.08e-10 | 3.76e-8 | 3.98e-13 | 3.14e-9 |
| Water, RHF/def2-SVP, C-PCM | -75.97153940623 | — | — | 6.99e-12 | 4.76e-9 |
| Formaldehyde, PBE0/def2-SVP | -114.28295402555 | 1.68e-5 | 1.12e-5 | 2.48e-8 | 2.81e-6 |
| Water, r²SCAN-3c | -76.41829494315 | 1.39e-5 | 2.13e-5 | — | — |
| Water, ωB97X-3c | -17.27091383086 | 2.40e-6 | 2.48e-6 | — | — |
| Water dimer, ωB97X-D3(BJ)/def2-SVP | -152.75083352274 | 7.98e-6 | 1.92e-5 | — | — |

## Internal checks

With density fitting and a pruned medium grid, central differences at ±0.001 bohr checked one component per case in native FP64. The largest difference was below 3e-7 hartree/bohr.

| System and method | Component | Absolute difference |
| --- | --- | ---: |
| Water, RHF/def2-SVP | O z | 6.96e-8 |
| Formaldehyde, PBE0/def2-SVP | C y | 1.86e-8 |
| Water, r²SCAN-3c | O z | 5.76e-8 |
| Water, RHF/def2-SVP, C-PCM | O z | 6.97e-8 |
| Water dimer, ωB97X-D3(BJ)/def2-SVP | Second O y | 2.92e-7 |
| Water, ωB97X-D3(0)/def2-SVP | O z | 4.90e-8 |
| Water, B3LYP-3c | O z | 5.56e-8 |
| Water, ωB97X-3c | O z | 6.30e-8 |
| OH⁻, RHF/def2-SVPD | O z | 2.88e-7 |

Across these nine cases plus RHF/cc-pVDZ water and RHF/def2-TZVPD and def2-TZVPPD hydroxide, switching from native FP64 to `MathMode::Auto` changed energies by at most 3.2e-12 hartree and gradients by at most 1.9e-10 hartree/bohr. Both modes used identical fitting and grid settings. cc-pVDZ always used direct integrals.

The atomic guess and adaptive damping reduced SCF iterations from 179 to 144 across 13 calculations. The largest energy change from the original solver was below 9e-11 hartree. The comparison covered the seven neutral systems in the first table, a B3LYP-3c water gradient and five single points. Benzene and glycine used PBE0/def2-TZVP and r²SCAN-3c. Benzene also used RHF/def2-TZVP.

## Numerical Hessians

Pauli Effect optimized each geometry to max |g| ≤ 1e-5 Eh/bohr, then used central differences at ±0.005 bohr. All runs used def2-SVP, direct integrals and native FP64. PySCF and ORCA used analytical Hessians at the same geometries. Masses in amu were H 1.008, C 12.011 and O 15.999.

Maximum absolute differences from PySCF for RHF, excluding translations and rotations.

| System | Modes | ΔH (Eh/bohr²) | Δν (cm⁻¹) |
| --- | ---: | ---: | ---: |
| Water | 3 | 9.85e-6 | 0.068 |
| CO₂ | 4 | 1.19e-4 | 0.070 |
| Formaldehyde | 6 | 4.59e-5 | 0.039 |
| Benzene | 30 | 1.46e-5 | 0.046 |

For water, maximum frequency and IR intensity differences from ORCA were 0.067 cm⁻¹ and 0.005 km/mol for RHF, and 0.282 cm⁻¹ and 0.016 km/mol for PBE0. PBE0 used the unpruned fine grid and ORCA used `DefGrid3`. Halving the RHF displacement changed frequencies by at most 0.052 cm⁻¹.

## GPU timings

Each batch reports median wall time in seconds for three single points per mode after one warmup per mode. Mode order alternated. Timings include setup, SCF and properties. Both modes used the atomic guess, density fitting and a pruned medium grid. Auto switches to native FP64 below an SCF residual of 1e-4. Negative percentages mean less time in Auto. Absolute times varied between batches.

| System and method | Native 1 | Auto 1 | Change | Native 2 | Auto 2 | Change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, PBE0/def2-SVP | 0.439 | 0.639 | +45.7% | 0.187 | 0.336 | +79.4% |
| Benzene, PBE0/def2-TZVP | 2.918 | 3.098 | +6.2% | 1.503 | 1.629 | +8.3% |
| Benzene, r²SCAN-3c | 3.988 | 5.321 | +33.4% | 1.949 | 2.612 | +34.0% |
| Benzene dimer, RHF/def2-TZVP | 4.837 | 4.006 | -17.2% | 3.046 | 2.697 | -11.4% |
| Benzene dimer, PBE0/def2-TZVP | 14.563 | 11.028 | -24.3% | 7.966 | 6.296 | -21.0% |

## Geometries

Coordinates in Å, in input order.

- Water used O (0, 0, 0) and H (0, ±0.757, 0.586).
- OH⁻ used O (0, 0, 0) and H (0, 0, 1).
- Formaldehyde used C (0, 0, 0), O (0.02, 0, 1.2), H (0, 0.94, −0.61) and H (0.1, −0.93, −0.57).
- The water dimer added O (0.2, 0.3, 3), H (0.3, 0.7, 3.85) and H (−0.1, −0.6, 3.15) to water.
- Benzene used concentric regular hexagons in the xy plane with radii 1.397 (C) and 2.48 (H), starting on +x. The dimer added a copy translated by (1.5, 0, 3.5).
- Glycine used N (−1.3, 0, 0), H (−1.65, 0.6, 0.76), H (−1.68, 0.39, −0.82), C (0.12, 0.14, 0), H (0.47, 0.75, 0.83), H (0.5, 0.6, −0.9), C (0.7, −1.27, 0.13), O (0.11, −2.28, −0.16), O (1.96, −1.31, 0.56) and H (2.18, −2.25, 0.59).
