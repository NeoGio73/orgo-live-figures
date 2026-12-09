"""Computed IR spectra for the Chapter 12 vibrations figure.

For each molecule:
  1. RDKit: 10 ETKDG conformers, MMFF-optimized; keep the lowest-energy one.
  2. PySCF B3LYP/6-31G*: optimize the geometry (Berny), then the analytic Hessian
     and a harmonic analysis.
  3. IR intensities: the dipole moment is computed at +dQ and -dQ along each
     normal coordinate (dQ = 0.02 angstrom amu^1/2), and
     I = 42.2561 km/mol * |d(mu)/dQ|^2 (mu in debye).
  4. Wavenumbers are scaled by 0.9614 (Scott and Radom, J. Phys. Chem. 1996,
     100, 16502, B3LYP/6-31G(d)).
Each molecule is written to OUT/<key>.json as soon as it finishes; a molecule
whose file exists is skipped, so an interrupted run can be restarted.
"""
import json, os, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lib
from pyscf.geomopt.berny_solver import optimize
from pyscf.hessian import thermo

OUT = os.environ.get("IR_OUT", "ir_data")
SCALE = 0.9614
DQ = 0.02            # angstrom * amu^0.5
KMMOL = 42.2561      # (D/angstrom)^2/amu -> km/mol

MOLS = [  # key, SMILES, name
    ("acetonitrile", "CC#N", "acetonitrile"),
    ("acetaldehyde", "CC=O", "acetaldehyde"),
    ("ethylamine", "CCN", "ethylamine"),
    ("dimethylamine", "CNC", "dimethylamine"),
    ("ethanol", "CCO", "ethanol"),
    ("aceticacid", "CC(=O)O", "acetic acid"),
    ("acetone", "CC(C)=O", "acetone"),
    ("allylalc", "C=CCO", "2-propen-1-ol"),
    ("butyne", "C#CCC", "1-butyne"),
    ("methylacetate", "COC(C)=O", "methyl acetate"),
    ("cyclobutanone", "O=C1CCC1", "cyclobutanone"),
    ("butene", "C=CCC", "1-butene"),
    ("butane", "CCCC", "butane"),
    ("cyclopentanone", "O=C1CCCC1", "cyclopentanone"),
    ("benzaldehyde", "O=Cc1ccccc1", "benzaldehyde"),
    ("cyclohexanone", "O=C1CCCCC1", "cyclohexanone"),
    # added for Chapter 15 (Figure 15.12 and the substitution patterns of Section 15.7)
    ("toluene", "Cc1ccccc1", "toluene"),
    ("oxylene", "Cc1ccccc1C", "o-xylene"),
    ("mxylene", "Cc1cccc(C)c1", "m-xylene"),
    ("pxylene", "Cc1ccc(C)cc1", "p-xylene"),
]


def start_geometry(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = 42
    cids = AllChem.EmbedMultipleConfs(m, numConfs=10, params=p)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    best = min(range(len(cids)), key=lambda i: res[i][1])
    conf = m.GetConformer(cids[best])
    atoms = [(a.GetSymbol(), tuple(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
    return atoms, bonds


def rks(mol):
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.verbose = 0
    return mf


def dipole(mol, coords_ang, dm0):
    m2 = mol.copy(); m2.set_geom_(coords_ang, unit="Angstrom")
    mf = rks(m2); mf.kernel(dm0=dm0)
    assert mf.converged
    return mf.dip_moment(unit="Debye", verbose=0)


def run(key, smi, name):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path):
        print(key, "done already"); return
    t0 = time.time()
    atoms, bonds = start_geometry(smi)
    mol = gto.M(atom=atoms, basis="6-31g*", verbose=0)
    mol_eq = optimize(rks(mol), maxsteps=100)
    mf = rks(mol_eq); e = mf.kernel(); assert mf.converged
    dm = mf.make_rdm1()
    hess = mf.Hessian().kernel()
    ha = thermo.harmonic_analysis(mol_eq, hess)
    freq = np.asarray(ha["freq_wavenumber"])
    imag = [complex(f) for f in freq if np.iscomplexobj(f) and abs(np.imag(f)) > 1e-6]
    freq = np.real(freq)
    modes = np.asarray(ha["norm_mode"])            # (nmode, natm, 3), amu^-1/2
    X0 = mol_eq.atom_coords(unit="Angstrom")
    mu0 = mf.dip_moment(unit="Debye", verbose=0)
    inten = []
    for k in range(len(freq)):
        d = modes[k] * DQ                           # angstrom
        mp = dipole(mol_eq, X0 + d, dm); mm = dipole(mol_eq, X0 - d, dm)
        dmu = (mp - mm) / (2 * DQ)
        inten.append(float(KMMOL * dmu @ dmu))
    # displacement vectors for animation, scaled so the largest atom move is 1
    disp = [(modes[k] / np.abs(modes[k]).max()).round(3).tolist() for k in range(len(freq))]
    out = {
        "key": key, "name": name, "smiles": smi, "method": "B3LYP/6-31G*",
        "scale": SCALE, "energy_hartree": float(e), "dipole_debye": float(np.linalg.norm(mu0)),
        "atoms": [{"el": mol_eq.atom_symbol(i), "xyz": X0[i].round(4).tolist()} for i in range(mol_eq.natm)],
        "bonds": bonds,
        "freq_unscaled": freq.round(1).tolist(),
        "freq": (freq * SCALE).round(0).tolist(),
        "intensity": [round(x, 2) for x in inten],
        "reduced_mass": np.asarray(ha["reduced_mass"]).round(3).tolist(),
        "modes": disp,
        "imaginary": [str(z) for z in imag],
        "seconds": round(time.time() - t0, 1),
    }
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
    print(f"{key}: {mol_eq.natm} atoms, {len(freq)} modes, imag={imag}, {out['seconds']} s", flush=True)


if __name__ == "__main__":
    print("threads", lib.num_threads(), flush=True)
    for key, smi, name in MOLS:
        run(key, smi, name)
