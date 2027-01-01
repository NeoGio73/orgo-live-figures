from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np
def ring_side(smi, a, b):
    """cis or trans for substituent atoms a, b on a ring: side of each substituent from the local normal,
    with the normals taken in one walking direction around the ring."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=3); AllChem.MMFFOptimizeMolecule(m)
    X = m.GetConformer().GetPositions()
    ring = [r for r in m.GetRingInfo().AtomRings() if any(m.GetAtomWithIdx(a).GetNeighbors()[0].GetIdx() == i or True for i in r)]
    sa = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()][0]; sb = [n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors()][0]
    ring = [r for r in m.GetRingInfo().AtomRings() if sa in r and sb in r][0]
    # order the ring as a walk
    order = [ring[0]]
    while len(order) < len(ring):
        nb = [n.GetIdx() for n in m.GetAtomWithIdx(order[-1]).GetNeighbors() if n.GetIdx() in ring and n.GetIdx() not in order]
        order.append(nb[0])
    def s(sub, at):
        k = order.index(at); p, q = order[k - 1], order[(k + 1) % len(order)]
        n = np.cross(X[p] - X[at], X[q] - X[at])
        return np.sign((X[sub] - X[at]) @ n)
    return "cis" if s(a, sa) == s(b, sb) else "trans"
