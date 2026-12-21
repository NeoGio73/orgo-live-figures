"""Chapter 11 molecules for the live figure (see ../../../tools/qcspecies.py for the method).

  SN1 substrates (Sections 11.4-11.5, Figure 11.13): alkyl chlorides and the carbocations
      they give, geometries optimized in water (IEF-PCM), for the heterolysis energy
      R-Cl -> R+ + Cl- in water. (Chlorides, not bromides: PySCF's 6-31+G* basis has no
      bromine, and the halide ion needs its diffuse functions.)
  Zaitsev's rule (Section 11.7): the alkenes an E2 or E1 reaction can give.
  Deuterium isotope effect (Section 11.8): harmonic frequencies of 1-bromo-2-phenylethane,
      with H or D on the benzylic carbon (same Hessian, different masses).
  E2 and cyclohexane conformation (Section 11.9, Figures 11.20-11.21): both chairs of
      chlorocyclohexane, menthyl chloride and neomenthyl chloride.
  SN2 transition state charge (Figure 11.5): single points with surfaces on three frames
      of the hydroxide + bromomethane path from the Computed Mechanism Animations project.

Run: SUB11_OUT=/path python3 compute.py [key ...]   (keys from SPECIES, plus "kie", "chairs", "pathesp")
"""
import json, os, sys, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, lib
from pyscf.hessian import thermo
from pyscf.geomopt.geometric_solver import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q  # noqa: E402

OUT = os.environ.get("SUB11_OUT", os.path.join(HERE, "sub11_data"))

# key: (SMILES, name, ESP surface, optimize in water)
SPECIES = {
    "MeCl_w": ("CCl", "chloromethane", False, True),
    "EtCl_w": ("CCCl", "chloroethane", False, True),
    "iPrCl_w": ("CC(C)Cl", "2-chloropropane", False, True),
    "tBuCl_w": ("CC(C)(C)Cl", "2-chloro-2-methylpropane", False, True),
    "allylCl_w": ("C=CCCl", "3-chloropropene (allyl chloride)", False, True),
    "BnCl_w": ("ClCc1ccccc1", "(chloromethyl)benzene (benzyl chloride)", False, True),
    "Cl-_w": ("[Cl-]", "chloride ion", False, True),
    "Me+": ("[CH3+]", "methyl cation", True, True),
    "Et+": ("C[CH2+]", "ethyl cation (primary)", True, True),
    "iPr+": ("C[CH+]C", "isopropyl cation (secondary)", True, True),
    "tBu+": ("C[C+](C)C", "tert-butyl cation (tertiary)", True, True),
    "allyl+": ("C=C[CH2+]", "allyl cation", True, True),
    "Bn+": ("[CH2+]c1ccccc1", "benzyl cation", True, True),
    # Zaitsev
    "1-butene": ("C=CCC", "1-butene", False, False),
    "t-2-butene": ("C/C=C/C", "trans-2-butene", False, False),
    "c-2-butene": ("C/C=C\\C", "cis-2-butene", False, False),
    "2M1B": ("C=C(C)CC", "2-methyl-1-butene", False, False),
    "2M2B": ("CC=C(C)C", "2-methyl-2-butene", False, False),
    "1MCH": ("CC1=CCCCC1", "1-methylcyclohexene", False, False),
    "MCH": ("C=C1CCCCC1", "methylenecyclohexane", False, False),
    # SN2 reactants for the identity reactions (sn2ts.py has the transition states)
    "Cl-": ("[Cl-]", "chloride ion", False, False),
    "MeCl": ("CCl", "chloromethane", False, False),
    "EtCl": ("CCCl", "chloroethane", False, False),
    "iPrCl": ("CC(C)Cl", "2-chloropropane", False, False),
    "tBuCl": ("CC(C)(C)Cl", "2-chloro-2-methylpropane", False, False),
    "neoCl": ("CC(C)(C)CCl", "1-chloro-2,2-dimethylpropane (neopentyl chloride)", False, False),
}

# ---------- deuterium isotope effect ----------
KIE_SMI = "BrCCc1ccccc1"   # 1-bromo-2-phenylethane; C1 bears Br, C2 (benzylic) loses H in the E2
SCALE = 0.9614             # B3LYP/6-31G* frequency scale factor, as in the Chapter 12 and 21 figures


def kie():
    path = os.path.join(OUT, "kie.json")
    if os.path.exists(path): print("skip kie", flush=True); return
    t0 = time.time()
    g, charge = Q.start(KIE_SMI)
    mol = optimize(Q.rks(gto.M(atom=g, basis=Q.OPT_BASIS, unit="Ang", verbose=0)), maxsteps=200)
    mf = Q.rks(mol); mf.conv_tol = 1e-10; mf.kernel(); assert mf.converged
    h = mf.Hessian().kernel()
    m = Chem.AddHs(Chem.MolFromSmiles(KIE_SMI))
    # the benzylic carbon is the CH2 bonded to the ring: atom 2 in the SMILES; find its H atoms by distance
    X = mol.atom_coords(unit="Ang"); sym = [mol.atom_symbol(i) for i in range(mol.natm)]
    cb = 2
    hs = [i for i in range(mol.natm) if sym[i] == "H" and np.linalg.norm(X[i] - X[cb]) < 1.2]
    assert len(hs) == 2, hs
    mass = np.array(mol.atom_mass_list(isotope_avg=True), dtype=float)
    out = {}
    for lab, mH in (("H", None), ("D", 2.01410178)):
        ms = mass.copy()
        if mH: ms[hs] = mH
        ha = thermo.harmonic_analysis(mol, h, mass=ms)
        f = np.real(np.asarray(ha["freq_wavenumber"])); modes = np.asarray(ha["norm_mode"])
        # stretches of the benzylic C-H (or C-D) bonds: modes where those bonds stretch most
        picks = []
        for i in range(len(f)):
            d = modes[i]; s = 0.0
            for hh in hs:
                u = X[hh] - X[cb]; u /= np.linalg.norm(u)
                s += abs(np.dot(d[hh] - d[cb], u))
            picks.append((s / np.sqrt((d ** 2).sum()), f[i]))
        st = sorted(picks, reverse=True)[:2]
        out[lab] = {"stretch_cm1": sorted(round(float(x[1]), 1) for x in st),
                    "zpe_kj": float(0.5 * np.sum(f[f > 0]) * 0.0119627)}   # cm-1 -> kJ/mol
    r = {"key": "kie", "smiles": KIE_SMI, "benzylic_H": hs, "scale": SCALE, **out,
         "method": "B3LYP/6-31G* harmonic frequencies (analytic Hessian, density fitting); D = 2.0141 u on both benzylic H",
         "seconds": round(time.time() - t0)}
    json.dump(r, open(path, "w")); print("kie", out, r["seconds"], "s", flush=True)


# ---------- chairs: axial and equatorial Cl ----------
CHAIRS = {
    "chlorocyclohexane": "ClC1CCCCC1",
    "menthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl",       # Cl in menthol's place (all three equatorial)
    "neomenthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl",   # epimer at the chlorine carbon
}


def ring_info(m, X):
    ri = m.GetRingInfo(); ring = [r for r in ri.AtomRings() if len(r) == 6][0]
    P = X[list(ring)]; c = P.mean(0); w, v = np.linalg.eigh((P - c).T @ (P - c)); nrm = v[:, 0]
    tors = []
    for k in range(6):
        a, b, cc, d = [X[ring[(k + j) % 6]] for j in range(4)]
        b0, b1, b2 = a - b, cc - b, d - cc; b1n = b1 / np.linalg.norm(b1)
        vv = b0 - (b0 @ b1n) * b1n; ww = b2 - (b2 @ b1n) * b1n
        tors.append(np.degrees(np.arctan2(np.cross(b1n, vv) @ ww, vv @ ww)))
    chair = all(40 < abs(t) < 75 for t in tors) and all(np.sign(tors[k]) != np.sign(tors[(k + 1) % 6]) for k in range(6))
    return ring, nrm, chair


def axial(m, X, nrm, atom_idx, ring):
    """Is the substituent on ring atom atom_idx axial? (bond nearly along the ring normal)"""
    r_at = [n.GetIdx() for n in m.GetAtomWithIdx(atom_idx).GetNeighbors() if n.GetIdx() not in ring and n.GetSymbol() != "H"]
    u = X[r_at[0]] - X[atom_idx]; u /= np.linalg.norm(u)
    return abs(u @ nrm) > 0.8


def chairs():
    path = os.path.join(OUT, "chairs.json")
    if os.path.exists(path): print("skip chairs", flush=True); return
    t0 = time.time(); res = {}
    for name, smi in CHAIRS.items():
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = list(AllChem.EmbedMultipleConfs(m, 60, randomSeed=3))
        en = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=4000)
        cl = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "Cl"][0]
        ccl = m.GetAtomWithIdx(cl).GetNeighbors()[0].GetIdx()
        best = {}
        for cid, (conv, e) in zip(cids, en):
            X = m.GetConformer(cid).GetPositions()
            ring, nrm, chair = ring_info(m, X)
            if not chair: continue
            u = X[cl] - X[ccl]; u /= np.linalg.norm(u)
            kind = "Cl axial" if abs(u @ nrm) > 0.8 else "Cl equatorial"
            # in the menthyl chlorides, record whether the methyl and isopropyl are axial too
            subs = []
            for a in ring:
                for n in m.GetAtomWithIdx(a).GetNeighbors():
                    if n.GetIdx() not in ring and n.GetSymbol() == "C":
                        v = X[n.GetIdx()] - X[a]; v /= np.linalg.norm(v); subs.append("ax" if abs(v @ nrm) > 0.8 else "eq")
            if kind not in best or e < best[kind][0]: best[kind] = (e, X.copy(), subs)
        out = {}
        for kind, (e, X, subs) in best.items():
            sym = [a.GetSymbol() for a in m.GetAtoms()]
            mol0 = gto.M(atom=list(zip(sym, X)), basis=Q.OPT_BASIS, unit="Ang", verbose=0)
            mol_eq = optimize(Q.rks(mol0), maxsteps=200)
            Xe = mol_eq.atom_coords(unit="Ang")
            ring, nrm, chair = ring_info(m, Xe)
            u = Xe[cl] - Xe[ccl]; u /= np.linalg.norm(u)
            still = ("Cl axial" if abs(u @ nrm) > 0.8 else "Cl equatorial") == kind
            mol = gto.M(atom=list(zip(sym, Xe)), basis=Q.SP_BASIS, unit="Ang", verbose=0)
            mf = Q.rks(mol); E = mf.kernel(); assert mf.converged
            heavy = [i for i, s in enumerate(sym) if s != "H"]
            xyz = Q.orient(Xe, heavy)
            bonds = [[i, j, round(float(np.linalg.norm(xyz[i] - xyz[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                     if np.linalg.norm(xyz[i] - xyz[j]) < Q.bond_cut(sym[i], sym[j])]
            out[kind] = {"energy_hartree": float(E), "chair_after_opt": bool(chair), "kept_class": bool(still),
                         "other_carbon_groups": subs, "mmff_kcal": round(float(e), 2),
                         "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)], "bonds": bonds}
            print(name, kind, E, round(time.time() - t0), "s", flush=True)
        res[name] = {"smiles": smi, "conformers": out}
    res["method"] = "Chairs from 60 RDKit/MMFF conformers (lowest of each kind); B3LYP/6-31G* gas-phase geometries; B3LYP/6-31+G* single points"
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(path, "w"))


# ---------- SN2 path frames: charge spread at the transition state ----------
MA = os.environ.get("MA_REPO", "/home/claude/neogio73/mechanism-animations")
PB = "def2-svpd"   # has bromine, with the diffuse functions bromide needs (PySCF's 6-31+G* has no Br)


def pathesp():
    man = json.load(open(os.path.join(MA, "reactions/sn2_hydroxide_bromomethane_m062x/04_meshes/manifest.json")))
    sym = man["symbols"]; F = man["frames"]; its = man["ts_frame"]
    for key, idx, name in (("sn2_start", 0, "hydroxide + bromomethane, start of the path"),
                           ("sn2_ts", its, "SN2 transition state"),
                           ("sn2_end", len(F) - 1, "methanol + bromide, end of the path")):
        path = os.path.join(OUT, key + ".json")
        if os.path.exists(path): print("skip", key, flush=True); continue
        t0 = time.time()
        X = np.array(F[idx]["xyz"], dtype=float)
        mol = gto.M(atom=list(zip(sym, X)), basis=PB, charge=-1, unit="Ang", verbose=0)
        mf = Q.rks(mol); e = mf.kernel(); assert mf.converged
        dm = mf.make_rdm1(); q = Q.iao_charges(mol, mf)
        heavy = [i for i, s in enumerate(sym) if s != "H"]
        xyz = Q.orient(X, heavy)
        mol = gto.M(atom=list(zip(sym, xyz)), basis=PB, charge=-1, unit="Ang", verbose=0)
        mf = Q.rks(mol); e = mf.kernel(); dm = mf.make_rdm1()
        res = {"key": key, "name": name, "charge": -1, "frame": idx, "energy_hartree": float(e),
               "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
               "bonds": [[i, j, round(float(np.linalg.norm(xyz[i] - xyz[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                         if np.linalg.norm(xyz[i] - xyz[j]) < Q.bond_cut(sym[i], sym[j])],
               "iao_charges": [round(float(v), 3) for v in q],
               "method": "B3LYP/def2-SVPD single point (gas) on the M06-2X-D3(0)/ma-def2-SVP (SMD water) path geometry"}
        lo_, hi_ = xyz.min(0) - Q.PAD, xyz.max(0) + Q.PAD
        n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
        ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
        G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
        rho = np.zeros(len(G))
        for i0 in range(0, len(G), 30000):
            ao = mol.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
        from skimage import measure
        v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3)
        v = v + lo_; esp = Q.esp_at(mol, dm, v / Q.BOHR)
        res.update({"verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
                    "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max()), "seconds": round(time.time() - t0)})
        json.dump(res, open(path, "w")); print(key, e, res["seconds"], "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    os.makedirs(OUT, exist_ok=True)
    for k in sys.argv[1:] or list(SPECIES) + ["pathesp", "kie", "chairs"]:
        if k == "kie": kie()
        elif k == "chairs": chairs()
        elif k == "pathesp": pathesp()
        else:
            smi, name, surf, ow = SPECIES[k]
            Q.run(k, smi, OUT, opt_water=ow, surface=surf, extra={"name": name})
