"""Carboxylic acid acidity, computed (Section 20.2, Tables 20.3 and 20.4; Section 20.4).

Each acid and its carboxylate: the deprotonation energy dE = E(A-) - E(HA) in water
and in the gas phase, set beside the measured pKa. Formate shows the two equal C-O
bonds of a carboxylate (Section 20.2). Ethanol is included for the comparison the
book makes with alcohols.
Method and outputs: see tools/qcspecies.py. Run: ACID20_OUT=dir python3 compute.py [keys]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import lib

ACIDS = {  # key: (acid SMILES, carboxylate SMILES, name, pKa from Tables 20.3 and 20.4 (ethanol: 16))
    "HCOOH": ("OC=O", "[O-]C=O", "formic acid", 3.75),
    "AcOH": ("CC(=O)O", "CC(=O)[O-]", "acetic acid", 4.76),
    "EtCOOH": ("CCC(=O)O", "CCC(=O)[O-]", "propanoic acid", 4.87),
    "TFA": ("OC(=O)C(F)(F)F", "[O-]C(=O)C(F)(F)F", "trifluoroacetic acid", 0.23),
    "glyc": ("OCC(=O)O", "OCC(=O)[O-]", "glycolic acid", 3.84),
    "acryl": ("C=CC(=O)O", "C=CC(=O)[O-]", "acrylic acid", 4.25),
    "EtOH": ("CCO", "CC[O-]", "ethanol", 16.0),
    "PhCOOH": ("OC(=O)c1ccccc1", "[O-]C(=O)c1ccccc1", "benzoic acid", 4.19),
    "pNO2": ("OC(=O)c1ccc(cc1)[N+](=O)[O-]", "[O-]C(=O)c1ccc(cc1)[N+](=O)[O-]", "p-nitrobenzoic acid", 3.41),
    "pCN": ("OC(=O)c1ccc(C#N)cc1", "[O-]C(=O)c1ccc(C#N)cc1", "p-cyanobenzoic acid", 3.55),
    "pCl": ("OC(=O)c1ccc(Cl)cc1", "[O-]C(=O)c1ccc(Cl)cc1", "p-chlorobenzoic acid", 4.0),
    "pMe": ("OC(=O)c1ccc(C)cc1", "[O-]C(=O)c1ccc(C)cc1", "p-methylbenzoic acid", 4.34),
    "pOMe": ("OC(=O)c1ccc(OC)cc1", "[O-]C(=O)c1ccc(OC)cc1", "p-methoxybenzoic acid", 4.46),
}

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("ACID20_OUT", "acid20_data")
    for k in sys.argv[1:] or list(ACIDS):
        a, b, name, pka = ACIDS[k]
        Q.run(k, a, out, extra={"name": name, "pKa": pka})
        Q.run(k + "_base", b, out, extra={"name": name + " (carboxylate)" if k != "EtOH" else "ethoxide", "pKa": pka})
