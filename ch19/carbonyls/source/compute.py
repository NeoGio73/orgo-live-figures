"""Aldehydes and ketones, computed (Sections 19.4, 19.5 and 19.13).

Formaldehyde, acetaldehyde, acetone and benzaldehyde with their hydrates (gem
diols) and water: the hydration energy dE = E(hydrate) - E(carbonyl) - E(H2O), in
water and in the gas phase, set beside the measured equilibria. Charge maps of the
carbonyl compounds and of propenal (an alpha,beta-unsaturated aldehyde).
Method and outputs: see tools/qcspecies.py. Run: CARB_OUT=dir python3 compute.py [keys]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import lib

SPECIES = {  # key: (SMILES, name, surface wanted)
    "H2O": ("O", "water", False),
    "HCHO": ("C=O", "formaldehyde", True),
    "MeCHO": ("CC=O", "acetaldehyde", True),
    "Me2CO": ("CC(C)=O", "acetone", True),
    "PhCHO": ("O=Cc1ccccc1", "benzaldehyde", True),
    "acro": ("C=CC=O", "propenal (acrolein)", True),
    "HCHO_h": ("OCO", "formaldehyde hydrate", False),
    "MeCHO_h": ("CC(O)O", "acetaldehyde hydrate", False),
    "Me2CO_h": ("CC(C)(O)O", "acetone hydrate", False),
    "PhCHO_h": ("OC(O)c1ccccc1", "benzaldehyde hydrate", False),
}

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("CARB_OUT", "carb_data")
    for k in sys.argv[1:] or list(SPECIES):
        s, name, surf = SPECIES[k]
        Q.run(k, s, out, surface=surf, extra={"name": name})
