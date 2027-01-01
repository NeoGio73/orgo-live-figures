"""An alpha helix and an antiparallel beta sheet of alanine, computed (Section 26.9, Figures 26.6 and 26.7).

Ac-(Ala)10-NHMe is built by RDKit with every backbone angle set to the alpha-helix values (phi -57, psi -47,
omega 180 degrees) and two Ac-(Ala)5-NHMe strands with the antiparallel beta-sheet values (phi -139,
psi 135); the second strand is the first turned 180 degrees about the sheet normal and slid until the
most N-H...O=C contacts line up. Each is then optimized with GFN2-xTB (xtb 6.8) in water (ALPB), with no
constraints, and measured: residues per turn, rise and pitch of the helix, N...O distances of its
i -> i+4 hydrogen bonds, and the same distances between the strands of the sheet.
Run: AMINO26_OUT=dir python3 peptides.py
"""
import json, os, subprocess, sys, tempfile, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as T

OUT = os.environ.get("AMINO26_OUT", "amino26_data")
XTB = ["xtb", "--gfn", "2", "--alpb", "water", "--opt", "normal"]

def peptide(n):
    """Ac-(Ala)n-NHMe with known atom order: Ac C=1; residue r: N 3+5r, CA 4+5r, CB 5+5r, C 6+5r, O 7+5r; NMe N 3+5n."""
    smi = "CC(=O)" + "N[C@@H](C)C(=O)" * n + "NC"
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m, maxIters=200)
    return m

def bb(n):
    """backbone indices per residue and the dihedral quadruples (phi, psi, omega)"""
    N = lambda r: 3 + 5 * r
    CA = lambda r: 4 + 5 * r
    C = lambda r: 6 + 5 * r if r >= 0 else 1
    phis = [(C(r - 1), N(r), CA(r), C(r)) for r in range(n)]
    psis = [(N(r), CA(r), C(r), N(r + 1)) for r in range(n)]
    omegas = [(0, 1, 3, 4)] + [(CA(r), C(r), N(r + 1), CA(r + 1) if r + 1 < n else 4 + 5 * n) for r in range(n)]
    return phis, psis, omegas

def set_backbone(m, n, phi, psi):
    conf = m.GetConformer(); phis, psis, omegas = bb(n)
    for q in omegas: T.SetDihedralDeg(conf, *q, 180.0)
    for r in range(n):
        T.SetDihedralDeg(conf, *phis[r], phi); T.SetDihedralDeg(conf, *psis[r], psi)
    return np.array(conf.GetPositions())

def xtb(sym, xyz, tag):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    r = subprocess.run(XTB + ["in.xyz"], cwd=d, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": os.environ.get("NTHREADS", "2")})
    open(os.path.join(OUT, tag + ".xtb.log"), "w").write(r.stdout[-20000:])
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), e, "GEOMETRY OPTIMIZATION CONVERGED" in r.stdout

def bonds_of(sym, xyz):
    out = []
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            r = np.linalg.norm(xyz[i] - xyz[j]); cut = 1.25 if "H" in (sym[i], sym[j]) else 1.80
            if r < cut: out.append([i, j, round(float(r), 4)])
    return out

def amide_h(m, n_idx):
    return [a.GetIdx() for a in m.GetAtomWithIdx(n_idx).GetNeighbors() if a.GetSymbol() == "H"][0]

def orient(xyz, heavy):
    c = xyz - xyz[heavy].mean(0); w, v = np.linalg.eigh(np.cov(c[heavy].T)); R = v[:, ::-1]
    if np.linalg.det(R) < 0: R[:, 2] *= -1
    return c @ R

def helix_params(ca):
    """Kahn's bisector method: axis, degrees turned per residue and rise per residue"""
    b = [(ca[i - 1] - ca[i]) + (ca[i + 1] - ca[i]) for i in range(1, len(ca) - 1)]
    ax = np.mean([np.cross(b[i], b[i + 1]) / np.linalg.norm(np.cross(b[i], b[i + 1])) for i in range(len(b) - 1)], 0); ax /= np.linalg.norm(ax)
    turn = np.mean([np.degrees(np.arccos(np.dot(b[i], b[i + 1]) / np.linalg.norm(b[i]) / np.linalg.norm(b[i + 1]))) for i in range(len(b) - 1)])
    rise = np.mean([abs(np.dot(ca[i + 1] - ca[i], ax)) for i in range(len(ca) - 1)])
    return turn, rise

def record(key, name, m, xyz, e, conv, extra):
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    heavy = [i for i, s in enumerate(sym) if s != "H"]
    x = orient(xyz, heavy)
    res = {"key": key, "name": name, "charge": 0, "smiles": Chem.MolToSmiles(Chem.RemoveHs(m)),
           "method": "GFN2-xTB geometry in water (ALPB), xtb 6.8", "energy_xtb_hartree": e, "converged": conv,
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, x)],
           "bonds": bonds_of(sym, x)}
    res.update(extra)
    json.dump(res, open(os.path.join(OUT, key + ".json"), "w"))

def helix(n=10):
    t0 = time.time(); m = peptide(n); xyz = set_backbone(m, n, -57.0, -47.0)
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz, e, conv = xtb(sym, xyz, "helix")
    ca = xyz[[4 + 5 * r for r in range(n)]]
    turn, rise = helix_params(ca[1:-1])
    hb = []   # C=O of residue i (or the acetyl, i = -1) to N-H of residue i+4
    for i in range(-1, n - 3):
        o = 2 if i < 0 else 7 + 5 * i; nn = 3 + 5 * (i + 4); h = amide_h(m, nn)
        hb.append({"O": o, "N": nn, "H": h, "NO": float(np.linalg.norm(xyz[o] - xyz[nn])), "HO": float(np.linalg.norm(xyz[o] - xyz[h]))})
    phis, psis, _ = bb(n); conf = m.GetConformer()
    for i, p in enumerate(xyz): conf.SetAtomPosition(i, p.tolist())
    dih = [[round(T.GetDihedralDeg(conf, *phis[r]), 1), round(T.GetDihedralDeg(conf, *psis[r]), 1)] for r in range(n)]
    record("helix", f"Ac-(Ala){n}-NHMe, α helix", m, xyz, e, conv,
           {"residues": n, "turn_deg": turn, "rise_A": rise, "per_turn": 360 / turn, "pitch_A": rise * 360 / turn, "hbonds": hb, "phi_psi": dih, "seconds": round(time.time() - t0)})
    print("helix", conv, round(360 / turn, 2), "res/turn", round(rise * 360 / turn, 2), "A pitch", [round(h["NO"], 2) for h in hb], round(time.time() - t0), "s", flush=True)

def sheet(n=5):
    t0 = time.time(); a = peptide(n); xa = set_backbone(a, n, -139.0, 135.0)
    sym1 = [x.GetSymbol() for x in a.GetAtoms()]; na = len(sym1)
    heavy = [i for i, s in enumerate(sym1) if s != "H"]
    # strand along x, the C=O / N-H plane as xy, side chains along z
    bbi = [3 + 5 * r for r in range(n)] + [4 + 5 * r for r in range(n)] + [6 + 5 * r for r in range(n)]
    c = xa - xa[bbi].mean(0); w, v = np.linalg.eigh(np.cov(c[bbi].T)); R = v[:, ::-1]
    if np.linalg.det(R) < 0: R[:, 2] *= -1   # a proper rotation: a reflection would turn L-alanine into D (review, Dec 2026)
    xa = c @ R
    # make the C=O directions lie along +-y: rotate about x so the carbonyls are in the xy plane
    co = np.mean([np.abs(xa[7 + 5 * r] - xa[6 + 5 * r]) for r in range(n)], 0)
    O = [7 + 5 * r for r in range(n)]; NH = [(3 + 5 * r, amide_h(a, 3 + 5 * r)) for r in range(n)] + [(3 + 5 * n, amide_h(a, 3 + 5 * n))]
    best = None
    for ang in np.radians(np.arange(0, 360, 5)):
        Rx = np.array([[1, 0, 0], [0, np.cos(ang), -np.sin(ang)], [0, np.sin(ang), np.cos(ang)]]); A = xa @ Rx.T
        B0 = A * np.array([-1, -1, 1])           # 180 degrees about z: antiparallel
        for dy in np.arange(4.4, 5.4, 0.1):
            for dx in np.arange(-3.5, 3.6, 0.25):
                B = B0 + np.array([dx, dy, 0])
                if np.min(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)) < 1.6: continue
                cnt = sum(1 for o in O for (nn, h) in NH if np.linalg.norm(A[o] - B[h]) < 2.4) + sum(1 for o in O for (nn, h) in NH if np.linalg.norm(B[o] - A[h]) < 2.4)
                if best is None or cnt > best[0]: best = (cnt, A, B)
    cnt, A, B = best
    xyz0 = np.vstack([A, B]); sym = sym1 + sym1
    xyz, e, conv = xtb(sym, xyz0, "sheet")
    hb = []
    for (o, pre) in [(o, 0) for o in O] + [(o, na) for o in O]:
        other = na if pre == 0 else 0
        for nn, h in NH:
            r = np.linalg.norm(xyz[pre + o] - xyz[other + h])
            if r < 2.6: hb.append({"O": pre + o, "N": other + nn, "H": other + h, "NO": float(np.linalg.norm(xyz[pre + o] - xyz[other + nn])), "HO": float(r),
                                   "angle": float(np.degrees(np.arccos(np.dot(xyz[other + nn] - xyz[other + h], xyz[pre + o] - xyz[other + h]) / np.linalg.norm(xyz[other + nn] - xyz[other + h]) / r)))})
    m2 = Chem.CombineMols(a, a)
    record("sheet", f"two Ac-(Ala){n}-NHMe strands, antiparallel β sheet", m2, xyz, e, conv,
           {"residues": n, "contacts_before": cnt, "hbonds": hb, "strand_atoms": na, "seconds": round(time.time() - t0)})
    print("sheet", conv, cnt, "contacts at start;", [round(h["NO"], 2) for h in hb], round(time.time() - t0), "s", flush=True)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for k in sys.argv[1:] or ["helix", "sheet"]: {"helix": helix, "sheet": sheet}[k]()
