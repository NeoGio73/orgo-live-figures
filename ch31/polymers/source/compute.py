"""Synthetic polymers, computed (Sections 31.1 and 31.2). All into POLY31_OUT/<key>.json.

  * Cationic polymerization (Section 31.1): ethylene, propene and 2-methylpropene and the carbocations their
    protonation gives (ethyl, isopropyl, tert-butyl), by tools/qcspecies.py (B3LYP/6-31G* geometries,
    B3LYP/6-31+G* energies, IAO charges and charge maps). Proton affinity = E(alkene) - E(cation),
    gas phase, electronic energies only.
  * Anionic polymerization (Section 31.1): ethylene, methyl acrylate, acrylonitrile and methyl
    alpha-cyanoacrylate (super glue), the same recipe, plus each one's LUMO energy (B3LYP/6-31+G*, gas).
  * Tacticity (Section 31.2): 12-unit polypropylene chains (CH3-[CH2-CH(CH3)]12-H), isotactic, syndiotactic
    and atactic, built by RDKit with the backbone set to the planar zigzag of Figure 31.2 and optimized by
    GFN2-xTB with every backbone dihedral held at 180 degrees; plus the isotactic chain relaxed from a
    trans-gauche (3_1 helix) start, both gauche signs tried, and the syndiotactic chain relaxed freely.
Run: POLY31_OUT=dir python3 compute.py [keys]
"""
import json, os, random, subprocess, sys, tempfile, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as T

OUT = os.environ.get("POLY31_OUT", "poly31_data")
DFT = {
    "ethylene": ("C=C", "ethylene"), "propene": ("CC=C", "propene"), "isobutylene": ("CC(C)=C", "2-methylpropene"),
    "ethyl_cat": ("C[CH2+]", "ethyl cation"), "ipr_cat": ("C[CH+]C", "isopropyl cation"), "tbu_cat": ("C[C+](C)C", "tert-butyl cation"),
    "acrylate": ("C=CC(=O)OC", "methyl acrylate"), "acrylonitrile": ("C=CC#N", "acrylonitrile"),
    "cyanoacrylate": ("C=C(C#N)C(=O)OC", "methyl α-cyanoacrylate"),
}
N = 12


def lumo(key):
    import qcspecies as Q
    from pyscf import gto
    d = json.load(open(os.path.join(OUT, key + ".json")))
    if "lumo_ev" in d: return
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis=Q.SP_BASIS, charge=d["charge"], unit="Ang", verbose=0)
    mf = Q.rks(mol); mf.kernel(); assert mf.converged
    e = mf.mo_energy; occ = mf.mo_occ
    d["lumo_ev"] = float(e[occ == 0][0] * 27.2114); d["homo_ev"] = float(e[occ > 0][-1] * 27.2114)
    json.dump(d, open(os.path.join(OUT, key + ".json"), "w")); print(key, "LUMO", round(d["lumo_ev"], 3), flush=True)


def xtb(sym, xyz, tag, constrain=()):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    args = ["xtb", "in.xyz", "--gfn", "2", "--opt", "tight", "--cycles", "4000"]
    if constrain:
        open(os.path.join(d, "x.inp"), "w").write("$constrain\n  force constant=1.0\n" + "".join(f"  {c}\n" for c in constrain) + "$end\n")
        args += ["--input", "x.inp"]
    r = subprocess.run(args, cwd=d, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "2"})
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    assert "GEOMETRY OPTIMIZATION CONVERGED" in r.stdout, tag
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), e


def chain(tags):
    """CH3-[CH2-CH(CH3)]n-H; tags[i] is '@' or '@@' for unit i. With the same writing for every unit, equal tags
    are the same configuration along the chain (isotactic), alternating tags syndiotactic."""
    smi = "C" + "".join(f"C[C{t}H](C)" for t in tags[:-1]) + "CC(C)"   # the last CH carries the end H (CH3-...-H): no radical, and no stereocenter at the end (review, Dec 2026)
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=3); AllChem.MMFFOptimizeMolecule(m)
    bb = [0]
    for i in range(len(tags)): bb += [1 + 3 * i, 2 + 3 * i]   # backbone heavy-atom indices in SMILES order
    return smi, m, bb


def set_backbone(m, bb, pattern):
    conf = m.GetConformer()
    for k in range(len(bb) - 3):
        T.SetDihedralDeg(conf, *bb[k:k + 4], pattern[k % len(pattern)])
    return np.array(conf.GetPositions())


def side(m, bb, xyz):
    """+1/-1 for each methyl: which side of the zigzag plane it points to"""
    P = xyz[bb]; c = P.mean(0); u, s, vt = np.linalg.svd(P - c); nrm = vt[2]
    out = []
    for a in m.GetAtoms():
        if a.GetIdx() in bb or a.GetSymbol() != "C": continue
        out.append(int(np.sign((xyz[a.GetIdx()] - c) @ nrm)))
    return out


def rec(key, name, m, xyz, e, **kw):
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    d = {"key": key, "name": name, "charge": 0, "method": "GFN2-xTB", "xtb_hartree": e, "units": N,
         "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
         "bonds": [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), 0] for b in m.GetBonds()], **kw}
    json.dump(d, open(os.path.join(OUT, key + ".json"), "w")); print(key, round(e, 6), kw.get("note", ""), flush=True)


def run_chains():
    random.seed(31)
    sets = {"iso": ["@"] * N, "syndio": ["@", "@@"] * (N // 2), "atactic": [random.choice(["@", "@@"]) for _ in range(N)]}
    for key, tags in sets.items():
        smi, m, bb = chain(tags)
        sym = [a.GetSymbol() for a in m.GetAtoms()]
        x0 = set_backbone(m, bb, [180.0])
        cons = [f"dihedral: {bb[k] + 1}, {bb[k + 1] + 1}, {bb[k + 2] + 1}, {bb[k + 3] + 1}, 180.0" for k in range(len(bb) - 3)]
        x, e = xtb(sym, x0, key + "_zz", cons)
        rec(f"{key}_zigzag", f"{key}tactic polypropylene, planar zigzag", m, x, e, smiles=smi, sides=side(m, bb, x), backbone=bb, note="zigzag held")
        if key == "iso":
            best = None
            for g in (60.0, -60.0):
                xh, eh = xtb(sym, set_backbone(m, bb, [180.0, g]), f"iso_h{int(g)}")
                if best is None or eh < best[1]: best = (xh, eh, g)
            rec("iso_helix", "isotactic polypropylene, relaxed from a trans-gauche (3₁ helix) start", m, best[0], best[1], smiles=smi, backbone=bb, gauche=best[2], note="helix")
        if key == "syndio":
            xs, es = xtb(sym, x0, "syn_free")
            rec("syndio_free", "syndiotactic polypropylene, relaxed from the zigzag", m, xs, es, smiles=smi, backbone=bb, note="free")
            best = None
            for g in (60.0, -60.0):   # the T2G2 helix of crystalline syndiotactic polypropylene
                xt, et = xtb(sym, set_backbone(m, bb, [180.0, 180.0, g, g]), f"syn_tg{int(g)}")
                if best is None or et < best[1]: best = (xt, et, g)
            rec("syndio_t2g2", "syndiotactic polypropylene, relaxed from a TTGG (T2G2 helix) start", m, best[0], best[1], smiles=smi, backbone=bb, gauche=best[2], note="t2g2")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    keys = sys.argv[1:] or list(DFT) + ["chains"]
    for k in keys:
        if k == "chains": run_chains(); continue
        import qcspecies as Q
        Q.run(k, DFT[k][0], OUT, extra={"name": DFT[k][1]})
        if k in ("ethylene", "acrylate", "acrylonitrile", "cyanoacrylate"): lumo(k)
