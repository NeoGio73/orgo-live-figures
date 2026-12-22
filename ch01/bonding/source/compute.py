"""Structure and bonding, computed (Chapter 1). All into BOND1_OUT/<key>.json.

  * Table 1.2: CH4, C2H6, C2H4, C2H2 and the fragments their bonds break into (H, CH3, C2H5, C2H3, C2H,
    triplet CH2, doublet CH): (U)B3LYP/6-31G* geometries and harmonic frequencies (zero-point energies scaled
    by 0.9806, Scott & Radom 1996), (U)B3LYP/def2-TZVP single points. Bond dissociation energies D0 =
    E(fragments) - E(molecule) + ZPE difference, gas phase, 0 K.
  * Hybrid orbitals (Sections 1.6-1.9): intrinsic bond orbitals (IBOs, Knizia 2013) of the four hydrocarbons
    at B3LYP/6-31G*: the localized orbitals a chemist would call the C-H, C-C sigma and C-C pi bonds.
  * Molecular orbitals (Section 1.11): the canonical sigma and sigma* MOs of H2 and pi and pi* MOs of ethylene.
  * Other atoms (Section 1.10): NH3, H2O, methylamine, methanol, methanethiol, dimethyl sulfide and methyl
    phosphate dianion (geometry in water) by tools/qcspecies.py, for bond angles and charge maps.
Orbital surfaces: marching cubes at +/-ISO_MO (e^1/2/bohr^3/2), each lobe's sign stored as +/-1.
Bond strengths also at CCSD(T)/cc-pVTZ (frozen core) on the same geometries (part cc).
Run: BOND1_OUT=dir python3 compute.py [parts: bde cc ibo mo hetero]
"""
import base64, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lo, lib
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

OUT = os.environ.get("BOND1_OUT", "bond1_data")
BOHR, HART, ZPE_SCALE, ISO_MO = 0.529177210903, 2625.4996, 0.9806, 0.06
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
SPECIES = {   # key: (SMILES, spin = unpaired electrons)
    "CH4": ("C", 0), "C2H6": ("CC", 0), "C2H4": ("C=C", 0), "C2H2": ("C#C", 0), "H2": ("[H][H]", 0),
    "H": ("[H]", 1), "CH3": ("[CH3]", 1), "C2H5": ("C[CH2]", 1), "C2H3": ("C=[CH]", 1), "C2H": ("C#[C]", 1),
    "CH2": ("[CH2]", 2), "CH": ("[CH]", 1)}
BDE = [("CH4", "C–H", ["CH3", "H"], 439), ("C2H6", "C–C", ["CH3", "CH3"], 377), ("C2H6", "C–H", ["C2H5", "H"], 421),
       ("C2H4", "C=C", ["CH2", "CH2"], 728), ("C2H4", "C–H", ["C2H3", "H"], 464), ("C2H2", "C≡C", ["CH", "CH"], 965),
       ("C2H2", "C–H", ["C2H", "H"], 558)]


def b64(a): return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()
def ks(mol):
    mf = (dft.UKS(mol) if mol.spin else dft.RKS(mol)).density_fit(auxbasis="def2-universal-jkfit")
    mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.max_cycle = 300
    return mf
def geom(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() == 1: return [(m.GetAtomWithIdx(0).GetSymbol(), (0.0, 0.0, 0.0))]
    AllChem.EmbedMolecule(m, randomSeed=7)
    c = m.GetConformer()
    return [(a.GetSymbol(), tuple(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]
def orient(X, sym):
    """center; C-C axis (or the heavy atoms' long axis) along x; molecular plane (if any) the xy plane"""
    c = X - X.mean(0)
    if len(X) < 3:
        d = c[1] - c[0] if len(X) == 2 else np.array([1.0, 0, 0]); d = d / np.linalg.norm(d)
        R = np.eye(3)
        if abs(d @ R[0]) < 0.999:
            v = np.cross(d, R[0]); s = np.linalg.norm(v); cth = d @ R[0]; K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
            return c @ (np.eye(3) + K + K @ K * ((1 - cth) / s ** 2)).T
        return c
    _, _, vt = np.linalg.svd(c); R = vt.copy()
    if np.linalg.det(R) < 0: R[2] *= -1
    return c @ R.T


def run_species(key):
    path = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(path): return json.load(open(path))
    t0 = time.time(); smi, spin = SPECIES[key]
    mol = gto.M(atom=geom(smi), basis="6-31g*", spin=spin, unit="Ang", verbose=0)
    if mol.natm > 1: mol = optimize(ks(mol), maxsteps=200)
    mf = ks(mol); e_opt = mf.kernel(); assert mf.converged, key
    zpe = 0.0; freqs = []
    if mol.natm > 1:
        from pyscf.hessian import thermo
        h = mf.Hessian().kernel()
        fr = thermo.harmonic_analysis(mol, h)
        w = np.asarray(fr["freq_wavenumber"]); freqs = [float(np.real(x)) for x in w]
        zpe = float(np.sum(np.real(w[np.isreal(w) & (np.real(w) > 0)])) / 2 * 1.239841984e-4 / 27.211386 * ZPE_SCALE)   # hartree
    X = orient(mol.atom_coords(unit="Ang"), [mol.atom_symbol(i) for i in range(mol.natm)])
    sym = [mol.atom_symbol(i) for i in range(mol.natm)]
    big = gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", spin=spin, unit="Ang", verbose=0)
    mf2 = ks(big); e = mf2.kernel(); assert mf2.converged, key
    s2 = float(mf2.spin_square()[0]) if spin else 0.0
    res = {"key": key, "smiles": smi, "spin": spin, "e_opt_hartree": float(e_opt), "energy_hartree": float(e), "zpe_hartree": zpe, "freqs_cm": freqs, "s2": s2,
           "atoms": [{"el": s, "xyz": [round(float(v), 5) for v in x]} for s, x in zip(sym, X)], "seconds": round(time.time() - t0)}
    json.dump(res, open(path, "w")); print(key, round(e, 6), "ZPE", round(zpe * HART, 1), "kJ/mol", "<S2>", round(s2, 3), res["seconds"], "s", flush=True)
    return res


def surfaces(mol, coeff, X, pad=3.5, h=0.16, iso=ISO_MO):
    lo_, hi_ = X.min(0) - pad, X.max(0) + pad
    n = [int(np.ceil((hi_[i] - lo_[i]) / h)) + 1 for i in range(3)]
    ax = [lo_[i] + h * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / BOHR
    vol = np.zeros(len(G))
    for i0 in range(0, len(G), 40000): vol[i0:i0 + 40000] = mol.eval_gto("GTOval", G[i0:i0 + 40000]) @ coeff
    vol = vol.reshape(n)
    vs, fs, ss, k = [], [], [], 0
    for sgn in (1, -1):
        if (sgn * vol).max() < iso: continue
        v, f, _, _ = measure.marching_cubes(sgn * vol, level=iso, spacing=(h, h, h))
        vs.append(v + lo_); fs.append(f + k); ss.append(np.full(len(v), float(sgn))); k += len(v)
    return np.vstack(vs).astype(np.float32), np.vstack(fs).astype(np.uint32), np.concatenate(ss).astype(np.float32)


def orbital_record(key, name, mol, X, sym, coeff, extra):
    v, f, s = surfaces(mol, coeff, X)
    bonds = [[i, j, round(float(np.linalg.norm(X[i] - X[j])), 4)] for i in range(len(X)) for j in range(i + 1, len(X)) if np.linalg.norm(X[i] - X[j]) < (1.25 if "H" in (sym[i], sym[j]) else 1.75)]
    res = {"key": key, "name": name, "charge": 0, "atoms": [{"el": e, "xyz": [round(float(x), 4) for x in p]} for e, p in zip(sym, X)], "bonds": bonds,
           "verts": b64(v), "faces": b64(f), "esp": b64(s), "esp_min_au": -1.0, "esp_max_au": 1.0, **extra}
    json.dump(res, open(os.path.join(OUT, key + ".json"), "w")); print(key, name, len(v), "vertices", flush=True)


def closed_shell(key):
    d = run_species(key); sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
    mf = ks(mol); mf.kernel(); assert mf.converged
    return mol, mf, X, sym


def run_ibo():
    for key in ("CH4", "C2H6", "C2H4", "C2H2"):
        mol, mf, X, sym = closed_shell(key)
        occ = mf.mo_coeff[:, mf.mo_occ > 0]
        iao = lo.iao.iao(mol, occ)
        ibo = lo.ibo.ibo(mol, occ, iaos=iao)
        # population of each IBO on each atom (via IAOs)
        iao_o = lo.orth.vec_lowdin(iao, mol.intor("int1e_ovlp"))
        S = mol.intor("int1e_ovlp")
        c_iao = iao_o.T @ S @ ibo
        from pyscf.lo.iao import reference_mol
        ref = reference_mol(mol)
        owner = np.array([int(l.split()[0]) for l in ref.ao_labels()])
        pops = np.array([[np.sum(c_iao[owner == a, k] ** 2) for a in range(mol.natm)] for k in range(ibo.shape[1])])
        C = [i for i, s in enumerate(sym) if s == "C"]
        pick = []
        for k in range(ibo.shape[1]):
            p = pops[k]
            if p.max() > 0.95: continue   # core 1s or lone
            heavy = [a for a in range(mol.natm) if p[a] > 0.25]
            zw = None
            if len(C) == 2 and all(c in heavy for c in C) and len(heavy) == 2:
                # sigma or pi: weight of the orbital off the C-C axis (x) in the yz directions at the bond midpoint
                kind = "cc"
            elif len(heavy) == 2 and any(sym[a] == "H" for a in heavy):
                kind = "ch"
            else:
                continue
            pick.append((kind, k))
        mid = X[C].mean(0) if len(C) == 2 else X[C[0]]
        out = []
        if key == "CH4": out = [("ibo_CH4_CH", "methane: one C–H σ bond (sp³–1s)", [k for kd, k in pick if kd == "ch"][0])]
        else:
            ccs = [k for kd, k in pick if kd == "cc"]
            # value of each C-C orbital on the bond axis at the midpoint: large for sigma, ~0 for pi
            ax = mol.eval_gto("GTOval", (mid / BOHR)[None, :])
            onaxis = {k: abs(float((ax @ ibo[:, k]).ravel()[0])) for k in ccs}
            sig = max(ccs, key=lambda k: onaxis[k]); pis = [k for k in ccs if k != sig]
            if key == "C2H6": out = [("ibo_C2H6_CC", "ethane: the C–C σ bond (sp³–sp³)", sig)]
            if key == "C2H4": out = [("ibo_C2H4_sigma", "ethylene: the C=C σ bond (sp²–sp²)", sig), ("ibo_C2H4_pi", "ethylene: the C=C π bond (p–p)", pis[0])]
            if key == "C2H2": out = [("ibo_C2H2_sigma", "acetylene: the C≡C σ bond (sp–sp)", sig), ("ibo_C2H2_pi1", "acetylene: one of the two C≡C π bonds", pis[0])]
            print(key, "C-C IBOs", len(ccs), "on-axis values", {k: round(v, 3) for k, v in onaxis.items()}, flush=True)
        for okey, name, k in out:
            # hybrid character of the orbital on carbon: s and p shares of its carbon IAO population
            cl = [i for i, l in enumerate(ref.ao_labels()) if owner[i] in C]
            s_pop = sum(c_iao[i, k] ** 2 for i in cl if "2s" in ref.ao_labels()[i])
            p_pop = sum(c_iao[i, k] ** 2 for i in cl if "2p" in ref.ao_labels()[i])
            orbital_record(okey, name, mol, X, sym, ibo[:, k], {"molecule": key, "s_share": float(s_pop / (s_pop + p_pop)), "atom_pops": [round(float(x), 3) for x in pops[k]]})


def run_mo():
    for key in ("H2", "C2H4"):
        mol, mf, X, sym = closed_shell(key)
        E = mf.mo_energy; occ = mf.mo_occ
        if key == "H2":
            sel = [(0, "mo_H2_sigma", "H₂: σ bonding MO"), (1, "mo_H2_sigmastar", "H₂: σ* antibonding MO")]
        else:
            S = mol.intor("int1e_ovlp"); lab = mol.ao_labels()
            oop = np.array([("pz" in l) or ("dxz" in l) or ("dyz" in l) for l in lab])
            def piw(c): pop = c * (S @ c); return pop[oop].sum() / pop.sum()
            pis = [i for i in range(len(E)) if piw(mf.mo_coeff[:, i]) > 0.95]
            ho = [i for i in pis if occ[i] > 0][-1]; lu = [i for i in pis if occ[i] == 0][0]
            sel = [(ho, "mo_C2H4_pi", "ethylene: π bonding MO"), (lu, "mo_C2H4_pistar", "ethylene: π* antibonding MO")]
        for i, okey, name in sel:
            orbital_record(okey, name, mol, X, sym, mf.mo_coeff[:, i], {"molecule": key, "eV": float(E[i] * 27.211386), "occ": float(occ[i])})


HETERO = {"NH3": "N", "H2O": "O", "methylamine": "CN", "methanol": "CO", "methanethiol": "CS", "dimethylsulfide": "CSC", "methylphosphate": "COP(=O)([O-])[O-]"}
def run_hetero():
    import qcspecies as Q
    for k, smi in HETERO.items(): Q.run(k, smi, OUT, opt_water=(k == "methylphosphate"))


def fix_linear(key="C2H"):
    """C2H came out of the optimizer a hair off linear (0.006 A), so the harmonic analysis treated it as bent and lost one
    component of its degenerate bend. Straighten it onto the x axis and redo the Hessian there."""
    path = os.path.join(OUT, f"sp_{key}.json"); d = json.load(open(path))
    if d.get("linearized"): return
    sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    X[:, 1:] = 0.0
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", spin=d["spin"], unit="Ang", verbose=0)
    mol = optimize(ks(mol), maxsteps=100)
    X = mol.atom_coords(unit="Ang"); X[:, 1:] = 0.0
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", spin=d["spin"], unit="Ang", verbose=0)
    mf = ks(mol); e_opt = mf.kernel(); assert mf.converged
    from pyscf.hessian import thermo
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel())
    w = np.real(np.asarray(fr["freq_wavenumber"]))
    big = gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", spin=d["spin"], unit="Ang", verbose=0)
    mf2 = ks(big); e = mf2.kernel(); assert mf2.converged
    d.update({"e_opt_hartree": float(e_opt), "energy_hartree": float(e), "freqs_cm": [float(x) for x in w],
              "zpe_hartree": float(np.sum(w[w > 0]) / 2 * 1.239841984e-4 / 27.211386 * ZPE_SCALE), "linearized": True,
              "atoms": [{"el": s_, "xyz": [round(float(v), 5) for v in x]} for s_, x in zip(sym, X)]})
    json.dump(d, open(path, "w")); print(key, "linear freqs", [round(x) for x in w], flush=True)


def run_cc():
    """CCSD(T)/cc-pVTZ (frozen core) single points at the B3LYP/6-31G* geometries: RHF reference for closed shells,
    ROHF orbitals with unrestricted CCSD(T) for the radicals and triplet CH2."""
    from pyscf import scf, cc
    for key in SPECIES:
        path = os.path.join(OUT, f"sp_{key}.json"); d = json.load(open(path))
        if "ccsdt_hartree" in d: continue
        t0 = time.time()
        mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="cc-pvtz", spin=d["spin"], unit="Ang", verbose=0, max_memory=2500)
        if key == "H":
            mf = scf.ROHF(mol).run(); e = float(mf.e_tot)
        else:
            mf = (scf.ROHF(mol) if d["spin"] else scf.RHF(mol)).run(conv_tol=1e-10); assert mf.converged
            if d["spin"]: mf = scf.addons.convert_to_uhf(mf); c = cc.UCCSD(mf)
            else: c = cc.CCSD(mf)
            c.frozen = sum(1 for a in d["atoms"] if a["el"] == "C")   # carbon 1s cores
            c.conv_tol = 1e-8; c.kernel(); assert c.converged
            e = float(c.e_tot + c.ccsd_t())
        d["ccsdt_hartree"] = e; d["ccsdt_seconds"] = round(time.time() - t0)
        json.dump(d, open(path, "w")); print(key, "CCSD(T)", round(e, 6), d["ccsdt_seconds"], "s", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    parts = sys.argv[1:] or ["bde", "cc", "ibo", "mo", "hetero"]
    if "bde" in parts:
        for k in SPECIES: run_species(k)
        fix_linear()
    if "cc" in parts: run_cc()
    if "ibo" in parts: run_ibo()
    if "mo" in parts: run_mo()
    if "hetero" in parts: run_hetero()
