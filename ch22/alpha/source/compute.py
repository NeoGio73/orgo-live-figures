"""Alpha hydrogens, enols and enolates, computed (Sections 22.1, 22.2, 22.5 and 22.6).

Each molecule of species22.py through tools/qcspecies.py (B3LYP/6-31G* geometry in the gas phase,
B3LYP/6-31+G* energies in gas and water, IAO charges, potential surface where wanted).
Run: ALPHA22_OUT=dir python3 compute.py [keys]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcspecies as Q
from pyscf import lib
from species22 import SPECIES

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("ALPHA22_OUT", "alpha22_data")
    for k in sys.argv[1:] or list(SPECIES):
        smi, name, surf = SPECIES[k]
        Q.run(k, smi, out, surface=surf, extra={"name": name})
