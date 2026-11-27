"""Shared calculation for the electrostatic-potential figures.

For one closed-shell molecule: optimize the geometry (B3LYP/def2-TZVP, with the
def2 effective core potential on iodine), then export
  - the 0.002 e/bohr^3 electron-density surface as a triangle mesh,
  - the electrostatic potential at every vertex of that surface,
  - bond lengths along the heavy-atom chain, the dipole moment, and
    intrinsic-atomic-orbital partial charges.

Geometry is reoriented so the first atom (carbon) sits at the origin and the
second atom lies on the +x axis.
"""
import base64, json
import numpy as np
from pyscf import gto, dft, lo
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

BOHR = 0.529177210903
ISO = 0.002          # e/bohr^3
STEP = 0.18          # angstrom
PAD = 4.2            # angstrom


def _mol(atoms, verbose=0):
    ecp = {'I': 'def2-tzvp'} if any(a[0] == 'I' for a in atoms) else None
    kw = dict(atom=[(s, tuple(c)) for s, c in atoms], basis='def2-tzvp', unit='Ang', verbose=verbose)
    if ecp:
        kw['ecp'] = ecp
    return gto.M(**kw)


def _scf(mol):
    mf = dft.RKS(mol)
    mf.xc = 'b3lyp'
    mf.grids.level = 4
    mf.conv_tol = 1e-10
    return mf


def _reorient(sym, xyz):
    xyz = xyz - xyz[0]
    ex = xyz[1] / np.linalg.norm(xyz[1])
    # pick the first hydrogen to fix the rotation about x
    h = next(i for i, s in enumerate(sym) if s == 'H')
    v = xyz[h] - (xyz[h] @ ex) * ex
    ez = v / np.linalg.norm(v)
    ey = np.cross(ez, ex)
    R = np.stack([ex, ey, ez])
    return xyz @ R.T


def _esp(mol, dm, pts_bohr):
    out = np.zeros(len(pts_bohr))
    Z = mol.atom_charges().astype(float)      # effective charges when an ECP is used
    R = mol.atom_coords()
    for i in range(len(Z)):
        out += Z[i] / np.linalg.norm(pts_bohr - R[i], axis=1)
    for k in range(0, len(pts_bohr), 400):
        blk = pts_bohr[k:k + 400]
        try:
            v = mol.intor('int1e_grids', grids=blk)          # (n, nao, nao)
            out[k:k + 400] -= np.einsum('gij,ij->g', v, dm)
        except Exception:
            for j, p in enumerate(blk):
                with mol.with_rinv_origin(p):
                    out[k + j] -= np.einsum('ij,ij', mol.intor('int1e_rinv'), dm)
    return out


def _iao_charges(mol, mf):
    occ = mf.mo_coeff[:, mf.mo_occ > 0]
    S = mf.get_ovlp()
    c = lo.vec_lowdin(lo.iao.iao(mol, occ), S)
    proj = c.T @ S @ occ
    pop = 2.0 * np.einsum('ij,ij->i', proj, proj)
    pm = lo.iao.reference_mol(mol)
    q = mol.atom_charges().astype(float)
    for i, (ia, *_rest) in enumerate(pm.ao_labels(fmt=False)):
        q[ia] -= pop[i]
    return q


def _b64(a):
    return base64.b64encode(a.tobytes()).decode()


def compute(name, atoms, log=print):
    mol0 = _mol(atoms)
    mol_eq = optimize(_scf(mol0), maxsteps=80)
    sym = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    xyz = _reorient(sym, mol_eq.atom_coords(unit='Ang'))
    mol = _mol(list(zip(sym, xyz)))
    mf = _scf(mol)
    e = mf.kernel()
    dm = mf.make_rdm1()
    # density grid
    lo_, hi_ = xyz.min(0) - PAD, xyz.max(0) + PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3) / BOHR
    rho = np.zeros(len(G))
    for k in range(0, len(G), 40000):
        ao = mol.eval_gto('GTOval', G[k:k + 40000])
        rho[k:k + 40000] = np.einsum('gi,ij,gj->g', ao, dm, ao)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=ISO, spacing=(STEP,) * 3)
    v = v + lo_
    esp = _esp(mol, dm, v / BOHR)
    dip = mf.dip_moment(unit='Debye', verbose=0)
    try:
        q = _iao_charges(mol, mf)
    except Exception as err:      # charges are a bonus, not required for the figure
        log('IAO charges failed:', err)
        q = None
    chain = [i for i, s in enumerate(sym) if s != 'H']
    bonds = {f'{sym[a]}-{sym[b]}': float(np.linalg.norm(xyz[a] - xyz[b]) * 100) for a, b in zip(chain, chain[1:])}
    res = {
        'name': name,
        'atoms': [{'el': s, 'xyz': [round(float(x), 4) for x in c]} for s, c in zip(sym, xyz)],
        'energy_Eh': float(e),
        'bond_lengths_pm': bonds,
        'dipole_D': float(np.linalg.norm(dip)),
        'dipole_vector_D': [float(x) for x in dip],
        'iao_charges_e': None if q is None else [round(float(x), 3) for x in q],
        'esp_min_au': float(esp.min()), 'esp_max_au': float(esp.max()),
        'surface': {
            'p': _b64(np.round(v / 8.0 * 32767).astype('<i2')),
            'i': _b64(f.astype('<u2') if len(v) < 65536 else f.astype('<u4')),
            'w': 2 if len(v) < 65536 else 4,
            'esp': _b64(np.clip(np.round(esp * 40000), -32767, 32767).astype('<i2')),
            'n': int(len(v)), 't': int(len(f)),
        },
    }
    log(name, 'E', e, 'bonds(pm)', bonds, 'dipole(D)', res['dipole_D'], 'q', res['iao_charges_e'],
        'ESP range (au)', res['esp_min_au'], res['esp_max_au'], 'verts', len(v))
    return res


def methyl(x_symbol, d, extra=()):
    """CH3-X starting geometry with X on +x; extra = [(symbol, x_position), ...]."""
    atoms = [('C', (0, 0, 0)), (x_symbol, (d, 0, 0))]
    atoms += [(s, (x, 0, 0)) for s, x in extra]
    for t in (0, 120, 240):
        a = np.radians(t)
        atoms.append(('H', (-0.357, 1.027 * np.cos(a), 1.027 * np.sin(a))))
    return atoms
