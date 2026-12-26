"""RI-RS against four-centre exchange: relative root mean square error of the induced dipole moment along z and lowest peak of the absorption spectrum, as a
Markdown table. Run it in the folder that contains runs/."""
import numpy as np
from plot_absorption_spectra import induced_dipole, spectrum, energy
print("| Functional | ADMM | Error of the dipole moment (%) | Lowest peak, four-centre (eV) | Lowest peak, RI-RS (eV) |\n|---|---|---|---|---|")
for functional in ("PBE0", "HSE06"):
    for admm in ("ADMM", "no_ADMM"):
        d, d_ri_rs = (induced_dipole(f"{functional}_{admm}_{x}")[1] for x in ("four_centre", "ri_rs"))
        n = min(len(d), len(d_ri_rs)); low = energy < 6
        peak = [energy[low][spectrum(f"{functional}_{admm}_{x}")[low].argmax()] for x in ("four_centre", "ri_rs")]
        print(f"| {functional} | {'with' if admm == 'ADMM' else 'without'} | {100*np.sqrt(np.mean((d[:n] - d_ri_rs[:n])**2)/np.mean(d[:n]**2)):.2f} | {peak[0]:.3f} | {peak[1]:.3f} |")
