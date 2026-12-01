#!/usr/bin/env python3
"""Re-evaluate archived pure-convection fields without changing the archive.
Requires numpy and scipy. Usage: python check_smith_hutton_reference.py archive.zip output.csv
"""
import zipfile, io, re, csv, sys
import numpy as np
from scipy.spatial import cKDTree

def norms(f,ref,w):
    mask=w>0; e=np.abs(f[mask]-ref[mask]); w=w[mask]
    if not np.all(np.isfinite(e)): return [float("nan")]*3
    scale=np.max(e); return [np.sum(w*e)/np.sum(w),scale*np.sqrt(np.sum(w*(e/scale)**2)/np.sum(w)) if scale else 0.,scale]

def mesh_weights(raw,xy):
    s=raw.decode(); lines=iter(s.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()); nb,nn,*_=map(int,next(lines).split()); pts={}
    for _ in range(nb):
        dim,tag,par,n=map(int,next(lines).split()); tags=[int(next(lines)) for _ in range(n)]
        for t in tags: pts[t]=[float(v) for v in next(lines).split()[:2]]
    tags=np.array(list(pts)); p=np.array(list(pts.values())); dist,idx=cKDTree(xy).query(p); assert len(p)==len(xy) and max(dist)<1e-8 and len(set(idx))==len(xy),(len(p),len(xy),max(dist))
    tagidx={t:i for t,i in zip(tags,idx)}; w=np.zeros(len(xy)); lines=iter(s.split('$Elements\n')[1].split('$EndElements')[0].splitlines()); nb,*_=map(int,next(lines).split())
    for _ in range(nb):
        dim,tag,typ,n=map(int,next(lines).split())
        for j in range(n):
            v=list(map(int,next(lines).split()))
            if typ==2:
                i=np.array([tagidx[t] for t in v[1:]]); a,b,c=xy[i]; area=abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))/2; w[i]+=area/3
    assert abs(w.sum()-2)<1e-8,w.sum(); return w

def main(archive,out):
    z=zipfile.ZipFile(archive); names=set(z.namelist()); rows=[]
    def load(p): return np.loadtxt(io.BytesIO(z.read(p)))
    for path in sorted(names):
        if 'Smith_Hutton_profile_problem' not in path or '/fi.' not in path or not path.endswith('.txt'): continue
        mt=re.search(r'rC_(\d+)\.Nx_(\d+)\.Ny_(\d+)',path)
        if not mt: continue
        r,nx,ny=map(int,mt.groups()); f=load(path)
        if 'unstructured' in path:
            x,y,phi=f[:,1],f[:,2],f[:,3]; w=mesh_weights(z.read(path.replace('/fi.','/mesh.').replace('.txt','.msh')),np.column_stack((x,y))); archived_error=f[:,-1]; domain=np.ones(len(x),dtype=bool)
        else:
            x1=load(path.replace('/fi.','/x.')); y1=load(path.replace('/fi.','/y.')); x,y=np.meshgrid(x1,y1,indexing='ij'); assert f.shape==x.shape
            hx=np.median(np.diff(x1));hy=np.median(np.diff(y1)); wx=np.maximum(0,np.minimum(x1+hx/2,1)-np.maximum(x1-hx/2,-1));wy=np.maximum(0,np.minimum(y1+hy/2,1)-np.maximum(y1-hy/2,0));w=wx[:,None]*wy[None,:];w[w<1e-12]=0; assert abs(w.sum()-2)<1e-8,w.sum(); phi=f; domain=w>0; archived_error=load(path.replace('/fi.','/error_sol.')) if path.replace('/fi.','/error_sol.') in names else None
        old=1+np.tanh(1000*(1-2*np.sqrt(x*x+y*y))); new=1+np.tanh(1000*(1-2*np.sqrt(np.maximum(0,x*x+y*y-x*x*y*y))));
        n0=norms(phi,old,w);n1=norms(phi,new,w);delta=norms(old,new,w)
        discrepancy=np.max(np.abs(archived_error[domain]-(phi-old)[domain])) if archived_error is not None else float('nan')
        status="nonfinite" if not np.all(np.isfinite(phi[domain])) else ("large_out_of_range" if np.max(np.abs(phi[domain]))>10 else "finite")
        rows.append([path,r,nx,ny,int(domain.sum()),w.sum(),*n0,*n1,*delta,discrepancy,status])
    with open(out,'w') as f:
        wr=csv.writer(f);wr.writerow(['archive_path','R_or_scheme','Nx','Ny','physical_nodes','area','L1_old','L2_old','Linf_old','L1_corrected','L2_corrected','Linf_corrected','L1_reference_difference','L2_reference_difference','Linf_reference_difference','max_archived_error_minus_phi_minus_old','field_status']);wr.writerows(rows)
    print('Processed',len(rows),'fields')
if __name__=='__main__': main(*sys.argv[1:])
