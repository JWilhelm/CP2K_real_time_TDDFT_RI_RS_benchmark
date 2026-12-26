"""LiH, 8 atoms, Gamma point, after a delta pulse: reads the complex orbitals of a CP2K real-time run (rt-RESTART.rtpwfn) and computes the short-range
exchange energy (erfc(0.5 r)/r) of the real and of the imaginary part of the density matrix with PySCF on a plane-wave grid (no RI).
Usage: pyscf_LiH8_real_time.py <rtpwfn file> ..."""
import sys, numpy as np
from pyscf.pbc import gto, dft
mesh = 45
li = [[0,[7.133127574876,0.277443782336],[1.999997046722,0.418209986449],[0.612030939985,0.305912589369],[0.084366737836,0.210640845338],[0.032613166298,0.112523830865]],
      [0,[7.133127574876,0.081564852833],[1.999997046722,0.163120764751],[0.612030939985,0.178229873051],[0.084366737836,-0.467205177084],[0.032613166298,-0.297593804585]]]
h = [[0,[10.068468228533,-0.0339174449],[2.680222868089,-0.1222022121],[0.791501539122,-0.4438188612],[0.239116150487,-0.4531821866],[0.082193184441,-0.1316128615]]]
a = 4.084
lines = open(sys.argv[1].rsplit("/", 1)[0] + "/run.inp").read().split("SCALED")[1].split("&END")[0].split("\n")
atoms = [(x.split()[0], [a*float(y) for y in x.split()[1:4]]) for x in lines if x.strip()]
cell = gto.M(a=np.eye(3)*a, atom=atoms, basis={"Li": li, "H": h}, pseudo="gth-pbe", mesh=[mesh]*3, precision=1e-10, verbose=4)

nao, nocc = cell.nao, cell.nelectron//2
S = cell.pbc_intor("int1e_ovlp"); mf = dft.RKS(cell); mf.xc = "SR_HF(0.5)"
def complex_orbitals(name):
    data, records, i = open(name, "rb").read(), [], 0
    while i < len(data):
        n = int(np.frombuffer(data[i:i+4], np.int32)[0]); records.append(data[i+4:i+4+n]); i += n + 8
    vectors = np.array([np.frombuffer(r, float) for r in records if len(r) == 8*nao][-2*nocc:])
    return vectors[:nocc].T + 1j*vectors[nocc:].T
for name in sys.argv[1:]:
    C = complex_orbitals(name); print(name, "deviation from orthonormality", abs(C.conj().T@S@C - np.eye(nocc)).max())
    P = 2*C@C.conj().T
    k_re = mf.get_k(cell, P.real, omega=-0.5); k_im = mf.get_k(cell, 1j*P.imag, omega=-0.5)
    e_re = -0.25*np.einsum("ij,ji", k_re, P.real).real; e_im = -0.25*np.einsum("ij,ji", k_im, 1j*P.imag).real
    print("RESULT", name, "E_x[Re P] %.6f  E_x[Im P] %.6f  total energy %.6f" % (e_re, e_im, mf.energy_tot(P, vhf=mf.get_veff(cell, P)).real))
