"""Rotational symmetry numbers for the stored structures, and the free-energy correction that goes with them.

PySCF's thermo() detects a molecule's point group at a tight tolerance, so an optimized geometry that is symmetric only to
about 0.001 Å often comes out with sigma = 1 (and sometimes with the right value). The free energies stored by the Chapter 5,
6, 8 and 15 compute scripts therefore carry whatever sigma PySCF found. sigma(atoms) here finds the true value: the number of
proper rotations (identity included) that map the molecule onto itself within `tol` Å. correct_g() moves a stored G
correction from the sigma used to the sigma wanted: G_rot = -RT ln q_rot and q_rot is proportional to 1/sigma, so
G(sigma_new) = G(sigma_old) + RT ln(sigma_new / sigma_old).

sigma_used.json beside each chapter's export.py holds the sigma PySCF used for each record (computed once with PySCF's own
rotational_symmetry_number on the same geometries) and the true sigma from this file.
"""
import itertools
import numpy as np

MASS = {"H": 1.00784, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "P": 30.974, "S": 32.06, "Cl": 35.45,
        "Br": 79.904, "B": 10.81, "Li": 6.94, "Si": 28.085, "Mg": 24.305, "I": 126.90, "Na": 22.990}
R_HARTREE = 3.166811563e-6   # gas constant in hartree/K


def _rot(axis, ang):
    a = axis / np.linalg.norm(axis); c, s = np.cos(ang), np.sin(ang); x, y, z = a
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


def _maps(R, X, el, tol):
    Y = X @ R.T
    for e in set(el):
        idx = [i for i, x in enumerate(el) if x == e]
        A, B = X[idx], Y[idx]
        d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
        if d.min(axis=0).max() > tol or d.min(axis=1).max() > tol: return False
    return True


def sigma(atoms, tol=0.05):
    """atoms: [{"el": "C", "xyz": [x, y, z]}, ...] in Å. Returns the rotational symmetry number."""
    el = [a["el"] for a in atoms]; X = np.array([a["xyz"] for a in atoms], float)
    if len(el) == 1: return 1
    m = np.array([MASS[e] for e in el]); X = X - (m[:, None] * X).sum(0) / m.sum()
    I = np.einsum("i,ij,ik->jk", m, X, X); I = np.trace(I) * np.eye(3) - I
    w, V = np.linalg.eigh(I)
    if w[0] < 1e-3 * w[2]:   # linear: sigma 2 with a centre of inversion, else 1
        return 2 if _maps(-np.eye(3), X, el, tol) else 1
    cand = [V[:, i] for i in range(3)]
    far = [x for x in X if np.linalg.norm(x) > 0.1]
    cand += far
    for i, j in itertools.combinations(range(len(el)), 2):
        if el[i] == el[j] and abs(np.linalg.norm(X[i]) - np.linalg.norm(X[j])) < tol:
            mid = (X[i] + X[j]) / 2
            if np.linalg.norm(mid) > 0.1: cand.append(mid)
            c = np.cross(X[i], X[j])
            if np.linalg.norm(c) > 0.1: cand.append(c)
    axes = []
    for a in cand:
        a = a / np.linalg.norm(a)
        if all(abs(abs(a @ b) - 1) > 1e-4 for b in axes): axes.append(a)
    ops = [np.eye(3)]
    for a in axes:
        for n in range(2, 9):
            for k in range(1, n):
                R = _rot(a, 2 * np.pi * k / n)
                if any(np.abs(R - O).max() < 1e-3 for O in ops): continue
                if _maps(R, X, el, tol): ops.append(R)
    return len(ops)


def correct_g(g_corr, sigma_old, sigma_new, T=298.15):
    """Stored G correction (hartree) computed with sigma_old, moved to sigma_new."""
    return g_corr + R_HARTREE * T * np.log(sigma_new / sigma_old)


def load_table(here):
    """sigma_used.json beside a chapter's export.py, or {} if there is none."""
    import json, os
    f = os.path.join(here, "sigma_used.json")
    return json.load(open(f)) if os.path.exists(f) else {}


def fix(d, key, table, to="true"):
    """Move a stored record's free-energy corrections from the sigma PySCF used to the true sigma (to="true") or to
    sigma = 1 (to="one", for a rate that counts each path once). Changes d in place and returns it; a record with no
    entry is left alone. Fields fixed: g_corr (298.15 K), g_corr_298 / g_corr_373 (those temperatures) and s_tot."""
    e = table.get(key)
    if not e or d is None: return d
    new = e["true"] if to == "true" else 1
    if new == e["used"]: return d
    if d.get("g_corr") is not None: d["g_corr"] = correct_g(d["g_corr"], e["used"], new, 298.15)
    for T in (298, 373):
        if d.get(f"g_corr_{T}") is not None: d[f"g_corr_{T}"] = correct_g(d[f"g_corr_{T}"], e["used"], new, T + 0.15)
    if d.get("s_tot") is not None: d["s_tot"] = d["s_tot"] - R_HARTREE * np.log(new / e["used"])
    d["sigma"] = new
    return d


if __name__ == "__main__":
    def mk(el, X): return [{"el": e, "xyz": list(x)} for e, x in zip(el, X)]
    t = 1.09 / np.sqrt(3)
    tests = {"CH4": (mk("CHHHH", [[0, 0, 0], [t, t, t], [t, -t, -t], [-t, t, -t], [-t, -t, t]]), 12),
             "H2O": (mk("OHH", [[0, 0, 0.12], [0, 0.76, -0.47], [0, -0.76, -0.47]]), 2),
             "NH3": (mk("NHHH", [[0, 0, 0.11]] + [[0.94 * np.cos(a), 0.94 * np.sin(a), -0.27] for a in (0, 2.0944, 4.1888)]), 3),
             "CO2": (mk("OCO", [[0, 0, -1.16], [0, 0, 0], [0, 0, 1.16]]), 2),
             "HCl": (mk("HCl", [[0, 0, 0], [0, 0, 1.27]]), 1)}
    for k, (a, want) in tests.items(): print(k, sigma(a), "want", want)
