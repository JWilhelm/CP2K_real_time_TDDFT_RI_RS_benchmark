# Real-time TDDFT with hybrid functionals and RI-RS exchange

Test cases for a CP2K pull request. Real-time TDDFT (`RUN_TYPE RT_PROPAGATION`) propagates the Kohn-Sham orbitals in time after a short electric field pulse; the Fourier transform of the dipole moment gives the absorption spectrum. With a hybrid functional, every step needs the exchange matrix of the real part (symmetric) and of the imaginary part (antisymmetric) of the density matrix. The pull request computes both with RI-RS (`DFT%XC%HF%RI_RS`, real-space resolution of the identity). The reference is the exchange matrix from four-centre integrals, which CP2K has already for real-time TDDFT.

![Absorption spectrum of p-nitroaniline](spectra.png)

## Test case

p-Nitroaniline (C₆H₆N₂O₂, 16 atoms), PBE0 and HSE06, with and without ADMM, four-centre and RI-RS exchange: 8 calculations.

- Basis set TZV2P-MOLOPT-PBE0-GTH, ADMM basis set admm-tzp, pseudopotentials GTH-PBE0, cutoff 300 Ry, cell 15 Å x 15 Å x 15 Å (not periodic)
- RI-RS: automatically generated RI basis (`AUTO_RI`, 1124 functions without ADMM and 708 with ADMM) and tabulated RI-RS grid (4176 points), all settings at their defaults
- Weak pulse along the axis of the molecule (z), 800 steps of 0.01 fs (8 fs)
- Spectrum: Fourier transform of the induced dipole moment along z, damped with exp(-γt), γ = 0.3 eV (half width at half maximum of every peak)
- A time step of 0.02 fs is too long for this molecule: the time propagation does not converge (warning "ARNOLDI method did not converge"), with four-centre and with RI-RS exchange

## Error of the induced dipole moment

Root mean square difference between RI-RS and four-centre exchange over all steps, relative to the root mean square of the induced dipole moment, and the lowest peak of the spectrum.

| Functional | ADMM | Error of the dipole moment (%) | Lowest peak, four-centre (eV) | Lowest peak, RI-RS (eV) |
|---|---|---|---|---|
| PBE0 | with | 0.65 | 4.102 | 4.102 |
| PBE0 | without | 0.70 | 4.100 | 4.099 |
| HSE06 | with | 0.52 | 4.049 | 4.049 |
| HSE06 | without | 0.41 | 4.047 | 4.047 |

## Time and memory

One node with 128 cores of the cluster Noctua 2; four calculations at the same time, each with 8 MPI ranks x 4 threads (32 cores). Memory: largest MPI rank x 8 ranks.

| Run | Steps | Time per step (s) | Memory (GB) | Warnings of the propagation |
|---|---|---|---|---|
| HSE06_ADMM_four_centre | 800 | 4.8 | 7.9 | 0 |
| HSE06_ADMM_ri_rs | 800 | 5.4 | 5.7 | 0 |
| HSE06_no_ADMM_four_centre | 800 | 5.7 | 13.4 | 0 |
| HSE06_no_ADMM_ri_rs | 800 | 4.5 | 5.3 | 0 |
| PBE0_ADMM_four_centre | 800 | 4.7 | 7.9 | 0 |
| PBE0_ADMM_ri_rs | 800 | 5.0 | 5.7 | 0 |
| PBE0_no_ADMM_four_centre | 800 | 5.5 | 13.5 | 0 |
| PBE0_no_ADMM_ri_rs | 800 | 4.2 | 5.3 | 0 |

Commit of the current CP2K master below the pull request: c9a0c4545c of 26 December 2026.

## Files

- `runs/<functional>_<ADMM or no_ADMM>_<four_centre or ri_rs>/`: input `run.inp`, output `run.out.gz`, dipole moment `dipole.dat`
- `make_inputs.py`: writes the inputs; `plot_absorption_spectra.py`: figure; `error_of_the_dipole_moment.py`, `collect_times_and_memory.py`: tables
