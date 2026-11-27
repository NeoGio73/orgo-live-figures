import numpy as np, json
from pyscf import gto, dft
from pyscf.geomopt.geometric_solver import optimize

atoms = '''
C   0.000   0.440  0.000
C  -1.230  -0.200  0.000
C   1.230  -0.200  0.000
H   0.000   1.530  0.000
H  -1.290  -1.280  0.000
H  -2.160   0.360  0.000
H   1.290  -1.280  0.000
H   2.160   0.360  0.000
'''
mol = gto.M(atom=atoms, basis='def2-tzvp', spin=1, charge=0, verbose=3, symmetry=False)
mf = dft.UKS(mol); mf.xc = 'b3lyp'; mf.grids.level = 4
mol_eq = optimize(mf, maxsteps=60)
mf = dft.UKS(mol_eq); mf.xc='b3lyp'; mf.grids.level=4; mf.conv_tol=1e-10
e = mf.kernel()
coords = mol_eq.atom_coords(unit='Ang')
np.save('coords.npy', coords)
from pyscf import lib
lib.chkfile.save_mol(mol_eq, 'allyl.chk')
import pickle
pickle.dump({'mo_coeff':mf.mo_coeff,'mo_occ':mf.mo_occ,'mo_energy':mf.mo_energy,'e_tot':e,'atom':[(mol_eq.atom_symbol(i), coords[i].tolist()) for i in range(mol_eq.natm)]}, open('scf.pkl','wb'))
print('E_tot (Eh):', e)
print('S^2:', mf.spin_square())
for i in range(mol_eq.natm): print(mol_eq.atom_symbol(i), coords[i])
d=lambda a,b: np.linalg.norm(coords[a]-coords[b])
print('C1-C2 (Å):', d(0,1), 'C2-C3 (Å):', d(0,2))
v1=coords[1]-coords[0]; v2=coords[2]-coords[0]
print('C-C-C angle (deg):', np.degrees(np.arccos(v1@v2/np.linalg.norm(v1)/np.linalg.norm(v2))))
