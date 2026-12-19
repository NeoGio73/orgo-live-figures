"""Ethers, epoxides and sulfides, computed (Sections 18.1, 18.5 and 18.7).

Dimethyl ether and dimethyl sulfide (bond angles, charge maps), ethylene oxide,
2,2-dimethyloxirane and its O-protonated form (acid-catalyzed ring opening: which
C-O bond is weakened), and the trimethylsulfonium ion. The two 2,2-dimethyloxirane
species are optimized in water (IEF-PCM), where acid-catalyzed opening happens;
the protonated epoxide is not a stable minimum in the gas phase.
Method and outputs: see tools/qcspecies.py. Run: ETH_OUT=dir python3 compute.py [keys]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import lib

SPECIES = {  # key: (SMILES, name, optimize in water)
    "Me2O": ("COC", "dimethyl ether", False),
    "Me2S": ("CSC", "dimethyl sulfide", False),
    "EO": ("C1CO1", "ethylene oxide", False),
    "DMO": ("CC1(C)CO1", "2,2-dimethyloxirane", True),
    "DMOH": ("CC1(C)C[OH+]1", "protonated 2,2-dimethyloxirane", True),
    "Me3S": ("C[S+](C)C", "trimethylsulfonium ion", False),
}

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("ETH_OUT", "eth_data")
    for k in sys.argv[1:] or list(SPECIES):
        s, name, ow = SPECIES[k]
        Q.run(k, s, out, opt_water=ow, extra={"name": name})
