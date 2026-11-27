import numpy as np, pickle, json, base64
from pyscf import gto, dft, lo
from skimage import measure
d = pickle.load(open('scf.pkl','rb'))
mol = gto.M(atom=[(s,c) for s,c in d['atom']], basis='def2-tzvp', spin=1, unit='Ang', verbose=0)
mo_a, mo_b = d['mo_coeff']; occ_a, occ_b = d['mo_occ']; e_a, e_b = d['mo_energy']
S = mol.intor('int1e_ovlp')
BOHR=0.529177210903
coords = np.array([c for s,c in d['atom']])
# grid in Angstrom
h=0.14; pad=3.4
lo_ = coords.min(0)-pad; hi_ = coords.max(0)+pad
lo_[2]=-23*h; hi_[2]=23*h
nx,ny,nz = [int(np.ceil((hi_[i]-lo_[i])/h))+1 for i in range(3)]; nz=47
xs=lo_[0]+h*np.arange(nx); ys=lo_[1]+h*np.arange(ny); zs=lo_[2]+h*np.arange(nz)
G=np.stack(np.meshgrid(xs,ys,zs,indexing='ij'),-1).reshape(-1,3)/BOHR
ao = mol.eval_gto('GTOval', G)
print('grid',nx,ny,nz, ao.shape)
# pi character: antisymmetric in z -> use AO pz content via reflection test on grid
def is_pi(c):
    v=(ao@c).reshape(nx,ny,nz)
    return np.abs(v+v[:,:,::-1]).max() < 2e-2*np.abs(v).max()
pi_a=[i for i in range(mo_a.shape[1]) if is_pi(mo_a[:,i])][:6]
pi_b=[i for i in range(mo_b.shape[1]) if is_pi(mo_b[:,i])][:6]
HA=27.211386
print('alpha pi MOs:', [(i, occ_a[i], round(e_a[i]*HA,3)) for i in pi_a])
print('beta  pi MOs:', [(i, occ_b[i], round(e_b[i]*HA,3)) for i in pi_b])
print('n alpha occ', int(occ_a.sum()), 'n beta occ', int(occ_b.sum()))
# densities
dm_a = (mo_a*occ_a)@mo_a.T; dm_b=(mo_b*occ_b)@mo_b.T
rho_a = np.einsum('gi,ij,gj->g', ao, dm_a, ao); rho_b=np.einsum('gi,ij,gj->g', ao, dm_b, ao)
spin = (rho_a-rho_b).reshape(nx,ny,nz)
print('spin density integral (e):', spin.sum()*(h/BOHR)**3, 'min/max (e/bohr^3)', spin.min(), spin.max())
# populations
def pops(dm, kind):
    if kind=='mulliken':
        p=np.einsum('ij,ji->i', dm, S)
    else:
        w,v=np.linalg.eigh(S); Sh=(v*np.sqrt(w))@v.T
        p=np.diag(Sh@dm@Sh)
    out=np.zeros(mol.natm)
    for i,(ia,*_) in enumerate(mol.ao_labels(fmt=False)): out[ia]+=p[i]
    return out
for k in ['mulliken','lowdin']:
    sp=pops(dm_a,k)-pops(dm_b,k)
    print(k,'spin pop:', [(mol.atom_symbol(i), round(float(sp[i]),3)) for i in range(mol.natm)])
# IAO-based spin populations (robust)
def iao_pop(mo_occ_coeff):
    c=lo.iao.iao(mol, mo_occ_coeff); c=lo.vec_lowdin(c,S)
    proj=c.T@S@mo_occ_coeff
    dmi=proj@proj.T
    pm=gto.M(atom=mol.atom, basis='minao', spin=1, unit='Ang', verbose=0)
    out=np.zeros(mol.natm)
    for i,(ia,*_) in enumerate(pm.ao_labels(fmt=False)): out[ia]+=dmi[i,i]
    return out, c, pm
pa,ciao_a,pm=iao_pop(mo_a[:,occ_a>0]); pb,_,_=iao_pop(mo_b[:,occ_b>0])
print('IAO spin pop:', [(mol.atom_symbol(i), round(float(pa[i]-pb[i]),3)) for i in range(mol.natm)])
np.save('iao_spin.npy', pa-pb)
# IAO pz on each carbon (from alpha occupied), non-orthogonalized for atomic look
c_raw=lo.iao.iao(mol, mo_a[:,occ_a>0])
labels=pm.ao_labels()
print([l for l in labels if '2p' in l])
pz_idx=[i for i,l in enumerate(labels) if l.strip().startswith(('0 C','1 C','2 C')) and '2pz' in l]
print('pz idx', pz_idx, [labels[i] for i in pz_idx])
def mesh(vol, iso):
    if vol.max()<iso: return None
    v,f,n,_=measure.marching_cubes(vol, level=iso, spacing=(h,h,h))
    v=v+lo_
    return v,f
def pack(v,f):
    # quantize to int16 over [-8,8] Å
    q=np.round(v/8.0*32767).astype('<i2')
    ft = f.astype('<u4') if len(v)>65535 else f.astype('<u2')
    return {'p':base64.b64encode(q.tobytes()).decode(), 'i':base64.b64encode(ft.tobytes()).decode(), 'n':int(len(v)), 't':int(len(f)), 'w':4 if len(v)>65535 else 2}
out={'atoms':[{'el':s,'xyz':[round(float(x),4) for x in c]} for s,c in d['atom']], 'surfaces':{}}
def add(name, vol, iso):
    for sgn,tag in [(1,'pos'),(-1,'neg')]:
        m=mesh(sgn*vol, iso)
        if m is None: continue
        out['surfaces'][name+'_'+tag]=pack(*m); print(name,tag,'verts',len(m[0]),'tris',len(m[1]))
# pi MOs (alpha), fix phases: psi1 positive above plane; psi2 positive above C1(left, x<0); psi3 positive above C2
zi=np.argmin(np.abs(zs-0.8))
def val_at(vol, xyz):
    i=np.argmin(np.abs(xs-xyz[0])); j=np.argmin(np.abs(ys-xyz[1])); return vol[i,j,zi]
names=['psi1','psi2','psi3']
ref=[coords[0], coords[1], coords[0]]
for nm,idx,r in zip(names, pi_a[:3], ref):
    vol=(ao@mo_a[:,idx]).reshape(nx,ny,nz)
    if val_at(vol,r)<0: vol=-vol
    add(nm, vol, 0.05)
    print(nm,'alpha MO index',idx,'occ',occ_a[idx],'E (eV)',e_a[idx]*HA)
for k,i in enumerate(pz_idx):
    vol=(ao@c_raw[:,i]).reshape(nx,ny,nz)
    cidx=int(labels[i].split()[0])
    if val_at(vol, coords[cidx])<0: vol=-vol
    add('pz_C%d'%cidx, vol, 0.08)
add('spin', spin, 0.004)
np.save('spin.npy', spin)
json.dump(out, open('allyl_data.json','w'))
import os; print('json bytes', os.path.getsize('allyl_data.json'))
