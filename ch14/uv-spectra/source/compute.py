"""Computed UV absorption for Figures 14.13 (1,3-butadiene), 14.14 (beta-carotene)
and 15.13 (benzene).

  - 1,3-butadiene: the TD-DFT states already computed for the Chapter 14 pi figure
    (ch14/conjugated-pi/source/conj_data/butadiene.json), not recomputed here.
  - benzene: geometry from the Chapter 15 aromatic figure (B3LYP/6-31G*),
    TD-B3LYP/6-31+G*, 12 singlet states.
  - beta-carotene (C40H56): too large to optimize at B3LYP/6-31G* on this
    machine overnight, so the geometry is MMFF (RDKit, lowest of 6 conformers,
    all-trans chain); TD-B3LYP/6-31G*, 4 singlet states (Tamm-Dancoff off).
    MMFF's chain has slightly more bond alternation than a DFT geometry would,
    which tends to push the computed absorption to shorter wavelength.
    The published result was run in ORCA 6.1.1 on the author's computer from
    the same geometry (orca/carotene_td.inp); this PySCF path is kept for reference.
Each result goes to OUT/<key>.json.
"""
import json, os, sys, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, tddft, lib

OUT = os.environ.get("UV_OUT", "uv_data")
AROM = os.environ.get("AROM_DATA", "")
EV = 27.211386


def td_run(key, name, atoms, basis, nstates, note):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path): return
    t0 = time.time()
    mol = gto.M(atom=atoms, basis=basis, unit="Ang", verbose=0)
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.kernel(); assert mf.converged
    print(key, "SCF done", round(time.time() - t0), "s", flush=True)
    td = tddft.TDDFT(mf); td.nstates = nstates; td.verbose = 0; td.kernel()
    f = td.oscillator_strength()
    nocc = int((mf.mo_occ > 0).sum())
    def main(i):   # the largest one-electron excitations in state i: [occupied below HOMO (0 = HOMO), virtual above LUMO (0 = LUMO), weight]
        x = np.asarray(td.xy[i][0]); w2 = x ** 2; w2 = w2 / w2.sum()
        top = np.argsort(w2.ravel())[::-1][:3]
        return [[int(nocc - 1 - k // x.shape[1]), int(k % x.shape[1]), round(float(w2.ravel()[k]), 3)] for k in top if w2.ravel()[k] > 0.05]
    st = [{"eV": float(w * EV), "nm": float(1239.84198 / (w * EV)), "f": float(fi), "main": main(i)} for i, (w, fi) in enumerate(zip(td.e, f))]
    out = {"key": key, "name": name, "method": "TD-B3LYP/" + basis, "note": note, "states": st,
           "atoms": [{"el": mol.atom_symbol(i), "xyz": mol.atom_coords(unit="Ang")[i].round(4).tolist()} for i in range(mol.natm)],
           "seconds": round(time.time() - t0)}
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(path, "w"))
    print(key, [(round(s["nm"]), round(s["f"], 3)) for s in st], out["seconds"], "s", flush=True)


def carotene_atoms():
    smi = "CC1=C(C(C)(C)CCC1)/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C1=C(C)CCCC1(C)C"
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert Chem.rdMolDescriptors.CalcMolFormula(m) == "C40H56"
    p = AllChem.ETKDGv3(); p.randomSeed = 5
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=6, params=p))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
    best = min(range(len(cids)), key=lambda i: res[i][1])
    c = m.GetConformer(cids[best])
    return [(a.GetSymbol(), tuple(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]


if __name__ == "__main__":
    lib.num_threads(2)
    jobs = sys.argv[1:] or ["benzene", "carotene"]
    if "benzene" in jobs:
        d = json.load(open(os.path.join(AROM, "benzene.json")))
        td_run("benzene", "benzene", [(a["el"], a["xyz"]) for a in d["atoms"]], "6-31+g*", 12,
               "geometry B3LYP/6-31G* from the Chapter 15 aromatic figure")
    if "carotene" in jobs:
        td_run("carotene", "β-carotene", carotene_atoms(), "6-31g*", 4,
               "geometry MMFF (RDKit); see the module note")
