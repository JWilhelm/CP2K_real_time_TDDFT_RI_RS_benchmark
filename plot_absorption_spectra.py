"""Absorption spectra of p-nitroaniline from real-time TDDFT: four-centre exchange against RI-RS exchange, PBE0 and HSE06, with and without ADMM.
Reads runs/<functional>_<ADMM or no_ADMM>_<exchange>/dipole.dat. Usage: plot_absorption_spectra.py <figure>.png"""
import re, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
DEBYE, HARTREE, FS = 2.541746, 27.211386, 41.341374
BROADENING = 0.3   # Lorentzian half width in eV
energy = np.linspace(2.0, 11.0, 9001)
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom", "mathtext.it": "Liberation Sans:italic"})

def induced_dipole(run):
    folder = f"runs/{run}"
    d = np.array(re.findall(r"Z= *(\S+)", open(folder + "/dipole.dat").read()), float)/DEBYE
    dt = float(re.search(r"TIMESTEP \[fs\] (\S+)", open(folder + "/run.inp").read()).group(1))
    return np.arange(len(d))*dt*FS, d - d[0]

def spectrum(run):
    t, d = induced_dipole(run)
    return energy*np.abs((d*np.exp((1j*energy[:, None] - BROADENING)*t/HARTREE)).sum(axis=1).imag)*t[1]

def figure(file_name):
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.2), sharex=True, sharey=True)
    cases = [(f, a) for f in ("PBE0", "HSE06") for a in ("no_ADMM", "ADMM")]
    for ax, (functional, admm), label in zip(axes.flat, cases, "abcd"):
        norm = spectrum(f"{functional}_{admm}_four_centre").max()
        ax.plot(energy, spectrum(f"{functional}_{admm}_four_centre")/norm, color="black", linewidth=1.8, label="four-centre exchange")
        ax.plot(energy, spectrum(f"{functional}_{admm}_ri_rs")/norm, color="tab:red", linestyle="--", linewidth=1.4, label="RI-RS exchange")
        ax.set_xlim(2, 11); ax.set_ylim(0, 1.6); ax.set_yticks([0, 1])
        ax.xaxis.set_major_locator(MultipleLocator(1))
        ax.grid(True, color="0.85", linewidth=0.5); ax.set_axisbelow(True)
        ax.text(0.02, 0.95, f"({label}) {functional}, {'with' if admm == 'ADMM' else 'without'} ADMM", transform=ax.transAxes, va="top")
    for ax in axes[1]: ax.set_xlabel("Energy (eV)")
    for ax in axes[:, 0]: ax.set_ylabel("Absorption (arb. units)")
    axes[0, 1].legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, fontsize=8, loc="upper right")
    fig.tight_layout(); fig.savefig(file_name, dpi=300)

if __name__ == "__main__":
    figure(sys.argv[1])
