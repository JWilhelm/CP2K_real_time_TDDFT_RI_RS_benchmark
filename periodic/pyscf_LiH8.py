"""LiH, 8 atoms, Gamma point: short-range Hartree-Fock (erfc(0.5 r)/r) with PySCF. Exchange on a plane-wave grid (FFTDF), no RI."""
import sys, numpy as np
from pyscf.pbc import gto, dft
mesh = int(sys.argv[1])
li = [[0,[7.133127574876,0.277443782336],[1.999997046722,0.418209986449],[0.612030939985,0.305912589369],[0.084366737836,0.210640845338],[0.032613166298,0.112523830865]],
      [0,[7.133127574876,0.081564852833],[1.999997046722,0.163120764751],[0.612030939985,0.178229873051],[0.084366737836,-0.467205177084],[0.032613166298,-0.297593804585]]]
h = [[0,[10.068468228533,-0.0339174449],[2.680222868089,-0.1222022121],[0.791501539122,-0.4438188612],[0.239116150487,-0.4531821866],[0.082193184441,-0.1316128615]]]
a = 4.084
atoms = [("Li" if (i+j+k)%2 == 0 else "H", (i*a/2, j*a/2, k*a/2)) for i in range(2) for j in range(2) for k in range(2)]
cell = gto.M(a=np.eye(3)*a, atom=atoms, basis={"Li": li, "H": h}, pseudo="gth-pbe", mesh=[mesh]*3, precision=1e-10, verbose=4)
mf = dft.RKS(cell); mf.xc = "SR_HF(0.5)"; mf.conv_tol = 1e-9; mf.kernel()
dm = mf.make_rdm1(); k = mf.get_k(cell, dm, omega=-0.5)
print("RESULT mesh", mesh, "total", mf.e_tot, "exchange", -0.25*np.einsum("ij,ji", k, dm))
