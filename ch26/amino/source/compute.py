"""Amino acids, peptides and proteins, computed (Sections 26.1, 26.4 and 26.11): small molecules.

Each molecule of species26.py through tools/qcspecies.py (B3LYP/6-31G* geometry, in the gas phase or
in water as species26.py says; B3LYP/6-31+G* energies in gas and water, IAO charges, potential surface
where wanted). A "dihedral" option holds that dihedral fixed with a geomeTRIC constraint.
The helix and sheet are made separately by peptides.py (GFN2-xTB).
Run: AMINO26_OUT=dir python3 compute.py [keys]
"""
import os, sys, tempfile, functools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcspecies as Q
from pyscf import lib
from species26 import SPECIES

ORIG_OPT = Q.optimize

def dihedral_file(i, j, k, l, deg):
    f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    f.write(f"$set\ndihedral {i + 1} {j + 1} {k + 1} {l + 1} {deg:.1f}\n"); f.close()
    return f.name

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("AMINO26_OUT", "amino26_data")
    for k in sys.argv[1:] or list(SPECIES):
        smi, name, surf, opt = SPECIES[k]
        extra = {"name": name}
        if "dihedral" in opt:
            Q.optimize = functools.partial(ORIG_OPT, constraints=dihedral_file(*opt["dihedral"]))
            extra["constrained_dihedral"] = list(opt["dihedral"])
        Q.run(k, smi, out, opt_water=opt.get("water", False), surface=surf, extra=extra)
        Q.optimize = ORIG_OPT
