"""Amines and heterocycles, computed (Sections 24.2-24.4, 24.7, 24.9).

Each molecule of species24.py through tools/qcspecies.py (B3LYP/6-31G* geometry in the gas phase,
B3LYP/6-31+G* energies in gas and water, IAO charges, potential surface where wanted).
The PLANAR keys are the same molecules optimized with the nitrogen held planar: a geomeTRIC constraint
fixes the dihedral a-N-b-c of the nitrogen and three neighbors at 180 degrees, the inversion transition state.
Run: AMINE24_OUT=dir python3 compute.py [keys]
"""
import os, sys, tempfile, functools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcspecies as Q
from pyscf import lib
from rdkit import Chem
from species24 import SPECIES, PLANAR

ORIG_OPT = Q.optimize

def planar_constraint(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    n = [a for a in m.GetAtoms() if a.GetSymbol() == "N"][0]
    a, b, c = [x.GetIdx() for x in n.GetNeighbors()]
    f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    f.write(f"$set\ndihedral {a + 1} {n.GetIdx() + 1} {b + 1} {c + 1} 180.0\n"); f.close()
    return f.name

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("AMINE24_OUT", "amine24_data")
    keys = sys.argv[1:] or list(SPECIES) + list(PLANAR)
    for k in keys:
        if k in PLANAR:
            smi, name, _ = SPECIES[PLANAR[k]]
            Q.optimize = functools.partial(ORIG_OPT, constraints=planar_constraint(smi))
            Q.run(k, smi, out, surface=False, extra={"name": name + ", planar nitrogen (inversion transition state)", "planar_constraint": True})
            Q.optimize = ORIG_OPT
        else:
            smi, name, surf = SPECIES[k]
            Q.run(k, smi, out, surface=surf, extra={"name": name})
