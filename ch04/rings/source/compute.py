"""Cycloalkanes computed (Chapter 4). All into RING4_OUT/<key>.json.

  part maps   - charge maps (tools/qcspecies.py: B3LYP/6-31G* geometry, B3LYP/6-31+G* charges and surface) of cyclopropane to
                cyclohexane, cis- and trans-decalin and norbornane; the twist-boat cyclohexane started from the Chapter 13
                ring-flip figure's twist-boat; intrinsic bond orbitals of a C-C bond in cyclopropane and in propane (bent bonds).
  part strain - ring strain, Figure 4.4: (CH2)n for n = 3-8 and hexane, heptane, octane (all anti) optimized with harmonic
                frequencies at B3LYP/6-31G*, single points at DF-MP2/cc-pVTZ (frozen core) and B3LYP-D3(BJ)/def2-TZVP.
                Strain = H298(ring) - n x [H298(octane) - H298(hexane)]/2 - [H298(hexane) - 6 x the same increment] ... see export.
  part axial  - axial vs equatorial monosubstituted cyclohexanes (Table 4.1), trans- and cis-1,2-dimethylcyclohexane,
                cis-1-tert-butyl-4-chlorocyclohexane and the decalins: conformers by RDKit/MMFF94, the best few of each kind
                re-ranked with GFN2-xTB, the lowest of each kind optimized at B3LYP-D3(BJ)/6-31G*, single points at
                DF-MP2/cc-pVTZ and B3LYP-D3(BJ)/def2-TZVP. MMFF94 energies are kept for the molecular-mechanics comparison.
Run: RING4_OUT=dir python3 compute.py [parts: maps strain axial]
"""
import json, os, sys, time, subprocess, tempfile, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qcspecies as Q
from pyscf import gto, dft, scf, lib, lo
from pyscf.mp import dfmp2
from pyscf.geomopt.geometric_solver import optimize
from rdkit import Chem
from rdkit.Chem import AllChem
from skimage import measure

OUT = os.environ.get("RING4_OUT", "ring4_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996
CORE = {"H": 0, "C": 1, "N": 1, "O": 1, "F": 1, "Cl": 5, "S": 5, "Br": 14}


def ks(mol, d3=True, basis_note=None):
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.grids.level = 4
    if d3: mf.disp = "d3bj"
    return mf

def singles(sym, X):
    big = gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", unit="Ang", verbose=0)
    mf = ks(big); e_dft = mf.kernel(); assert mf.converged
    mp = gto.M(atom=list(zip(sym, X)), basis="cc-pvtz", unit="Ang", verbose=0, max_memory=5000)
    hf = scf.RHF(mp).density_fit(); hf.conv_tol = 1e-10; hf.kernel(); assert hf.converged
    pt = dfmp2.DFMP2(hf, frozen=sum(CORE[s] for s in sym)); pt.kernel()
    return float(e_dft), float(pt.e_tot)

def atoms_of(sym, X): return [{"el": s, "xyz": [round(float(v), 5) for v in x]} for s, x in zip(sym, X)]

def surface_record(key, sym, X, extra=None):
    """charge map as in qcspecies (B3LYP/6-31+G*), for a geometry made here"""
    X = Q.orient(np.asarray(X), [i for i, s in enumerate(sym) if s != "H"])
    mol = gto.M(atom=list(zip(sym, X)), basis=Q.SP_BASIS, unit="Ang", verbose=0)
    mf = Q.rks(mol); e = mf.kernel(); assert mf.converged
    dm = mf.make_rdm1(); q = Q.iao_charges(mol, mf)
    lo_, hi_ = X.min(0) - Q.PAD, X.max(0) + Q.PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 30000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3); v = v + lo_
    esp = Q.esp_at(mol, dm, v / Q.BOHR)
    bonds = [[i, j, round(float(np.linalg.norm(X[i] - X[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym)) if np.linalg.norm(X[i] - X[j]) < Q.bond_cut(sym[i], sym[j])]
    res = {"key": key, "charge": 0, "atoms": atoms_of(sym, X), "bonds": bonds, "iao_charges": [round(float(x), 3) for x in q], "energy_hartree": float(e),
           "verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
           "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())}
    if extra: res.update(extra)
    return res


# ------------------------------------------------------------------------------------------------ maps
MAPS = {"cyclopropane": "C1CC1", "cyclobutane": "C1CCC1", "cyclopentane": "C1CCCC1", "cyclohexane": "C1CCCCC1",
        "norbornane": "C1CC2CCC1C2", "camphor": "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"}
def ibo_record(key, sym, X, pair, name):
    """the intrinsic bond orbital on the C-C bond pair[0]-pair[1] (B3LYP/6-31G*), as an orbital surface, plus how far its
    largest amplitude in the bond-bisecting plane sits from the C-C axis"""
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.kernel(); assert mf.converged
    occ = mf.mo_coeff[:, mf.mo_occ > 0]
    iaos = lo.iao.iao(mol, occ); ibo = lo.ibo.ibo(mol, occ, locmethod="IBO", iaos=iaos)
    a, b = pair; A, B = np.array(X[a]), np.array(X[b]); mid = (A + B) / 2 / Q.BOHR
    best, k = -1, None
    for j in range(ibo.shape[1]):
        v = abs(float((mol.eval_gto("GTOval", mid[None]) @ ibo[:, j]).ravel()[0]))
        if v > best: best, k = v, j
    c = ibo[:, k]
    # largest |psi| along the line through the bond midpoint, perpendicular to the bond, in the plane of the three ring carbons (or C-C-C of propane)
    others = [i for i, s in enumerate(sym) if s == "C" and i not in pair]
    u = (B - A) / np.linalg.norm(B - A); w = np.array(X[others[0]]) - (A + B) / 2; w = w - (w @ u) * u; w /= np.linalg.norm(w)
    ts = np.linspace(-1.2, 1.2, 481); line = ((A + B) / 2)[None] + ts[:, None] * w[None]
    amp = np.abs(mol.eval_gto("GTOval", line / Q.BOHR) @ c)
    off = float(ts[np.argmax(amp)])   # Angstrom, + toward the third carbon (inward), - outward
    # orbital surface
    P = np.array(X); lo_, hi_ = P.min(0) - 3.0, P.max(0) + 3.0; step = 0.15
    n = [int(np.ceil((hi_[i] - lo_[i]) / step)) + 1 for i in range(3)]
    ax = [lo_[i] + step * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
    psi = np.concatenate([mol.eval_gto("GTOval", G[i:i + 30000] / Q.BOHR) @ c for i in range(0, len(G), 30000)]).reshape(n)
    vs, fs, es = [], [], []
    for sgn in (1, -1):
        if (sgn * psi).max() < 0.06: continue
        v, f, _, _ = measure.marching_cubes(sgn * psi, level=0.06, spacing=(step,) * 3)
        fs.append(f + sum(len(x) for x in vs)); vs.append(v + lo_); es.append(np.full(len(v), float(sgn)))
    v, f, e = np.vstack(vs), np.vstack(fs), np.concatenate(es)
    bonds = [[i, j, round(float(np.linalg.norm(P[i] - P[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym)) if np.linalg.norm(P[i] - P[j]) < Q.bond_cut(sym[i], sym[j])]
    return {"key": key, "name": name, "charge": 0, "atoms": atoms_of(sym, P), "bonds": bonds, "offset_A": off, "cc_A": float(np.linalg.norm(B - A)),
            "verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(e.astype(np.float32))}

def run_maps():
    for k, s in MAPS.items(): Q.run(k, s, OUT)
    p = os.path.join(OUT, "twistboat.json")
    if not os.path.exists(p):
        t0 = time.time()
        txt = open(os.path.join(ROOT, "ch13", "ring-flip", "path_data.js")).read(); d = json.loads(txt[txt.index("=") + 1:].rstrip().rstrip(";"))
        fr = d["paths"][0]["frames"][-1]; sym = [a[0] for a in fr]; X = np.array([a[1:] for a in fr], float)
        mol = gto.M(atom=list(zip(sym, X)), basis=Q.OPT_BASIS, unit="Ang", verbose=0)
        mol = optimize(Q.rks(mol), maxsteps=200); X = mol.atom_coords(unit="Ang")
        e_opt = Q.rks(mol).kernel()
        res = surface_record("twistboat", sym, X, {"e_opt_hartree": float(e_opt), "seconds": round(time.time() - t0)})
        json.dump(res, open(p, "w")); print("twistboat", round(time.time() - t0), "s", flush=True)
    for key, smi, name in (("ibo_cyclopropane", "C1CC1", "cyclopropane: a C–C bond"), ("ibo_propane", "CCC", "propane: a C–C bond")):
        p = os.path.join(OUT, key + ".json")
        if os.path.exists(p): continue
        base = json.load(open(os.path.join(OUT, "cyclopropane.json"))) if key == "ibo_cyclopropane" else None
        if base is None:
            g, _ = Q.start(smi); mol = optimize(Q.rks(gto.M(atom=g, basis=Q.OPT_BASIS, unit="Ang", verbose=0)), maxsteps=200)
            sym = [mol.atom_symbol(i) for i in range(mol.natm)]; X = mol.atom_coords(unit="Ang")
        else:
            sym = [a["el"] for a in base["atoms"]]; X = np.array([a["xyz"] for a in base["atoms"]])
        res = ibo_record(key, sym, X, (0, 1), name); json.dump(res, open(p, "w")); print(key, "offset", round(res["offset_A"], 3), "A", flush=True)


# ------------------------------------------------------------------------------------------------ strain
def chain(n):
    m = Chem.AddHs(Chem.MolFromSmiles("C" * n)); AllChem.EmbedMolecule(m, randomSeed=1)
    c = m.GetConformer()
    from rdkit.Chem import rdMolTransforms
    for i in range(n - 3): rdMolTransforms.SetDihedralDeg(c, i, i + 1, i + 2, i + 3, 180.0)
    AllChem.MMFFOptimizeMolecule(m)
    return [a.GetSymbol() for a in m.GetAtoms()], np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
STRAIN = {f"ring{n}": n for n in range(3, 9)}
STRAIN.update({"hexane": -6, "heptane": -7, "octane": -8})
def run_strain():
    from pyscf.hessian import thermo
    for key, n in STRAIN.items():
        p = os.path.join(OUT, f"st_{key}.json")
        if os.path.exists(p): continue
        t0 = time.time()
        if n > 0:
            g, _ = Q.start("C1" + "C" * (n - 1) + "1"); sym = [a for a, _ in g]; X = np.array([x for _, x in g])
        else:
            sym, X = chain(-n)
        mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
        mf = ks(mol, d3=False); mol = optimize(mf, maxsteps=300)
        X = mol.atom_coords(unit="Ang")
        mf = ks(mol, d3=False); e_opt = mf.kernel(); assert mf.converged
        fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=False)
        w = np.asarray(fr["freq_wavenumber"], dtype=complex)
        nimag = int(np.sum(np.abs(w.imag) > 1)); w = np.real(w)
        th = thermo.thermo(mf, fr["freq_au"], 298.15, 101325)
        e_dft, e_mp2 = singles(sym, X)
        res = {"key": f"st_{key}", "n": n, "atoms": atoms_of(sym, X), "e_opt_631gs": float(e_opt), "e_b3lyp_tz": e_dft, "e_mp2_tz": e_mp2,
               "zpe_hartree": float(th["ZPE"][0]), "h298_corr_hartree": float(th["H_tot"][0] - th["E_elec"][0]), "n_imag": nimag,
               "freqs_cm": [float(x) for x in w], "seconds": round(time.time() - t0)}
        json.dump(res, open(p, "w")); print(key, "imag", nimag, round(e_mp2, 6), res["seconds"], "s", flush=True)


# ------------------------------------------------------------------------------------------------ axial / equatorial
SUBS = {"Me": "C", "Et": "CC", "iPr": "C(C)C", "tBu": "C(C)(C)C", "Ph": "c1ccccc1", "F": "F", "Cl": "Cl", "Br": "Br", "OH": "O", "CN": "C#N", "CO2H": "C(=O)O"}
def ring_info(m, conf):
    ri = m.GetRingInfo(); ring = [r for r in ri.AtomRings() if len(r) == 6 and all(m.GetAtomWithIdx(i).GetSymbol() == "C" and not m.GetAtomWithIdx(i).GetIsAromatic() for i in r)][0]
    P = np.array([list(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
    R = P[list(ring)]; c = R.mean(0); _, _, vt = np.linalg.svd(R - c); nrm = vt[2]
    return ring, P, nrm
def kind_of(m, conf, c_idx, x_idx):
    ring, P, nrm = ring_info(m, conf)
    b = P[x_idx] - P[c_idx]; return "ax" if abs(b @ nrm) / np.linalg.norm(b) > 0.8 else "eq"
def face_of(m, conf, c_idx, x_idx):
    ring, P, nrm = ring_info(m, conf)
    h = [n.GetIdx() for n in m.GetAtomWithIdx(c_idx).GetNeighbors() if n.GetSymbol() == "H"][0]
    return 1 if (P[x_idx] - P[c_idx]) @ nrm > (P[h] - P[c_idx]) @ nrm else -1

def xtb_energy(sym, X, workdir):
    d = tempfile.mkdtemp(dir=workdir)
    with open(os.path.join(d, "m.xyz"), "w") as f:
        f.write(f"{len(sym)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))
    r = subprocess.run(["xtb", "m.xyz", "--opt", "--gfn", "2"], cwd=d, capture_output=True, text=True)
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    L = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    Xo = np.array([[float(v) for v in l.split()[1:4]] for l in L if l.strip()])
    shutil.rmtree(d); return e, Xo

def all_chairs(m, conf):
    """every saturated all-carbon six-membered ring is a chair: ring torsions alternate in sign, each 40-75 degrees"""
    from rdkit.Chem import rdMolTransforms as T
    for r in m.GetRingInfo().AtomRings():
        if len(r) != 6 or not all(m.GetAtomWithIdx(i).GetSymbol() == "C" and not m.GetAtomWithIdx(i).GetIsAromatic() for i in r): continue
        t = [T.GetDihedralDeg(conf, r[i], r[(i + 1) % 6], r[(i + 2) % 6], r[(i + 3) % 6]) for i in range(6)]
        if not all(40 < abs(x) < 75 for x in t) or not all(t[i] * t[(i + 1) % 6] < 0 for i in range(6)): return False
    return True

def candidates(smi, classify, nconf=100, keep=3):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = AllChem.EmbedMultipleConfs(m, nconf, randomSeed=11)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    by = {}
    for cid, (conv, e) in zip(cids, res):
        if not all_chairs(m, m.GetConformer(cid)): continue
        k = classify(m, m.GetConformer(cid))
        if k is None: continue
        by.setdefault(k, []).append((e, cid))
    out = {}
    for k, L in by.items():
        L.sort(); seen, pick = [], []
        for e, cid in L:
            if any(abs(e - e0) < 0.05 for e0 in seen): continue
            seen.append(e); pick.append((e, cid))
            if len(pick) == keep: break
        out[k] = [(e * 4.184, np.array(m.GetConformer(cid).GetPositions())) for e, cid in pick]   # MMFF kcal -> kJ
    return [a.GetSymbol() for a in m.GetAtoms()], out, m

def run_family(key, smi, classify, kinds, workdir):
    p = os.path.join(OUT, f"ax_{key}.json")
    if os.path.exists(p): return
    t0 = time.time()
    sym, cands, m = candidates(smi, classify)
    assert all(k in cands for k in kinds), (key, list(cands))
    res = {"key": f"ax_{key}", "smiles": smi, "forms": {}}
    for k in kinds:
        ranked = sorted([(xtb_energy(sym, X, workdir), mm) for mm, X in cands[k]], key=lambda t: t[0][0])
        (e_x, X), e_mm = ranked[0]
        mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
        mol = optimize(ks(mol), maxsteps=300); X = mol.atom_coords(unit="Ang")
        conf = m.GetConformer(); [conf.SetAtomPosition(i, X[i].tolist()) for i in range(len(sym))]
        k_after = classify(m, conf) if all_chairs(m, conf) else "not a chair"
        e_dft, e_mp2 = singles(sym, X)
        res["forms"][k] = {"kind_after_opt": k_after, "mmff_kJ": float(min(mm for mm, _ in cands[k])), "xtb_hartree": float(e_x), "e_b3lyp_tz": e_dft, "e_mp2_tz": e_mp2,
                           "atoms": atoms_of(sym, X)}
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(p, "w"))
    f = res["forms"]; ks_ = list(f)
    print(key, {k: (f[k]["kind_after_opt"], round((f[k]["e_mp2_tz"] - f[ks_[0]]["e_mp2_tz"]) * HART, 2)) for k in ks_}, res["seconds"], "s", flush=True)

def run_axial():
    workdir = os.path.join(OUT, "xtb_tmp"); os.makedirs(workdir, exist_ok=True)
    for name, sub in SUBS.items():
        smi = "C1CCC(CC1)" + sub if sub[0] != "c" else "C1CCC(CC1)" + sub   # atom 3 is C1 of the ring carrying the substituent; atom 6 the substituent's first atom
        def cls(m, c, ci=3, xi=6): return kind_of(m, c, ci, xi)
        run_family(name, smi, cls, ["eq", "ax"], workdir)
    # trans- and cis-1,2-dimethylcyclohexane (labels from the substituent faces), cis-1-tert-butyl-4-chlorocyclohexane
    def two(ci1, xi1, ci2, xi2, want_cis):
        def cls(m, c):
            cis = face_of(m, c, ci1, xi1) == face_of(m, c, ci2, xi2)
            if cis != want_cis: return None
            return kind_of(m, c, ci1, xi1) + "," + kind_of(m, c, ci2, xi2)
        return cls
    run_family("trans12", "C[C@@H]1CCCC[C@H]1C", two(1, 0, 6, 7, False), ["eq,eq", "ax,ax"], workdir)
    run_family("cis12", "C[C@@H]1CCCC[C@@H]1C", two(1, 0, 6, 7, True), ["ax,eq", "eq,ax"], workdir)
    run_family("tBuCl", "CC(C)(C)C1CCC(Cl)CC1", two(4, 1, 7, 8, True), ["eq,ax", "ax,eq"], workdir)
    def dec(want_cis):
        def cls(m, c):
            ring, P, nrm = ring_info(m, c)
            b1, b2 = 3, 8
            h1 = [n.GetIdx() for n in m.GetAtomWithIdx(b1).GetNeighbors() if n.GetSymbol() == "H"][0]
            h2 = [n.GetIdx() for n in m.GetAtomWithIdx(b2).GetNeighbors() if n.GetSymbol() == "H"][0]
            cis = ((P[h1] - P[b1]) @ nrm > 0) == ((P[h2] - P[b2]) @ nrm > 0)
            return "chairs" if cis == want_cis else None
        return cls
    run_family("transdecalin", "C1CC[C@@H]2CCCC[C@H]2C1", dec(False), ["chairs"], workdir)
    run_family("cisdecalin", "C1CC[C@@H]2CCCC[C@@H]2C1", dec(True), ["chairs"], workdir)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    parts = sys.argv[1:] or ["maps", "axial", "strain"]
    for p in parts: {"maps": run_maps, "axial": run_axial, "strain": run_strain}[p]()
