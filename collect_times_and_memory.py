"""Mean wall time per time step and peak memory (largest MPI rank x 8 ranks) of every run, as a Markdown table. Usage: collect_times_and_memory.py <runs folder>"""
import gzip, re, sys, glob, os
print("| Run | Steps | Time per step (s) | Memory (GiB) | Warnings of the propagation |\n|---|---|---|---|---|")
for f in sorted(glob.glob(sys.argv[1] + "/*/run.out.gz")):
    t = gzip.open(f, "rt", errors="replace").read()
    s = [float(x) for x in re.findall(r"Time needed for propagation: +(\S+)", t)]
    m = re.findall(r"Estimated peak process memory \[MiB\] +(\d+)", t)
    print(f"| {os.path.basename(os.path.dirname(f))} | {len(s)} | {sum(s)/max(len(s), 1):.1f} | {float(m[-1])*8/1024 if m else float('nan'):.1f} | {t.count('did not converge')} |")
