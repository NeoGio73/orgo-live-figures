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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pyscf import lib

from acid_list import ACIDS  # noqa: E402

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("ACID20_OUT", "acid20_data")
    for k in sys.argv[1:] or list(ACIDS):
        a, b, name, pka = ACIDS[k]
        Q.run(k, a, out, extra={"name": name, "pKa": pka})
        Q.run(k + "_base", b, out, extra={"name": name + " (carboxylate)" if k != "EtOH" else "ethoxide", "pKa": pka})
