import os,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.transform import Rotation

def analyse(z,n):
    with z.open(n) as f:
        hdr={}
        for i,b in enumerate(f):
            if not b.startswith(b'#'):
                hline=i; break
            key,sep,val=b[1:].decode().strip().partition(':')
            if sep:hdr[key.strip()]=val.strip()
    w,h=int(hdr['NCOLS_ODD']),int(hdr['NROWS']); sx,sy=float(hdr['XSTEP']),float(hdr['YSTEP'])
    assert hdr['GRID']=='SqrGrid' and int(hdr['NCOLS_EVEN'])==w
    vals=np.zeros((h*w,3),np.float32); included=np.zeros(h*w,bool); counts=np.zeros(4,np.int64); k=0
    with z.open(n) as f:
      for d in pd.read_csv(f,sep=r'\s+',comment='#',header=None,usecols=[0,1,3,4,6,7,9],dtype=np.float32,chunksize=250000):
        a,b,x,y,ci,p,fit=d.to_numpy().T; p=p.astype(int)
        idx=np.arange(k,k+len(p))
        assert np.allclose(x,(idx%w)*sx,atol=.025,rtol=0) and np.allclose(y,(idx//w)*sy,atol=.025,rtol=0)
        assert np.max(p)<=2 and np.min(p)>=-1
        counts+=np.bincount(p+1,minlength=4)
        use=(p==0)&(ci>=float(os.getenv("MIN_CI","0")))&np.isfinite(a)&np.isfinite(b)
        included[idx]=use
        vals[idx,0]=np.sin(a)*np.sin(b); vals[idx,1]=-np.cos(a)*np.sin(b); vals[idx,2]=np.cos(b)
        k+=len(p)
    assert k==h*w
    ref=(vals[included].astype(np.float64).T@vals[included].astype(np.float64))/included.sum()
    # Numeric convention test against active intrinsic ZXZ for the first 10 entries.
    ar=np.array([[.9,.8,.7],[1.2,.7,.2]])
    manual=np.stack([np.sin(ar[:,0])*np.sin(ar[:,1]),-np.cos(ar[:,0])*np.sin(ar[:,1]),np.cos(ar[:,1])],1)
    assert np.allclose(manual,Rotation.from_euler('ZXZ',ar).apply([0,0,1]))
    support=included.reshape(h,w); v=vals.reshape(h,w,3)
    def integral(a):
      out=np.zeros((h+1,w+1),np.float64); out[1:,1:]=a
      np.cumsum(out,axis=0,out=out); np.cumsum(out,axis=1,out=out)
      return out
    def sums(ii,yy,xx,hh,ww):return ii[yy+hh,xx+ww]-ii[yy,xx+ww]-ii[yy+hh,xx]+ii[yy,xx]
    ii=integral(support)
    windows=[]
    for fraction in (1,.75,.50,.25,.125,.0625,.03125):
      for shape in (1,2,.5):
        hh,ww=round(h*np.sqrt(fraction/shape)),round(w*np.sqrt(fraction*shape))
        if not (1<=hh<=h and 1<=ww<=w): continue
        def pos(dim,length):return np.unique(np.r_[np.arange(0,dim-length+1,max(1,length//8)),dim-length])
        yy,xx=np.meshgrid(pos(h,hh),pos(w,ww),indexing='ij')
        yy,xx=yy.ravel(),xx.ravel()
        nv=sums(ii,yy,xx,hh,ww)
        ok=nv>=.70*hh*ww
        if ok.any():windows.append((fraction,shape,yy[ok],xx[ok],hh,ww,nv[ok],np.zeros(ok.sum())))
    del ii
    for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
      ii=integral(v[:,:,i]*v[:,:,j]*support)
      for frac,shape,yy,xx,hh,ww,nv,error in windows:
        err=sums(ii,yy,xx,hh,ww)/nv-ref[i,j]
        error[:] += (1 if i==j else 2)*err*err
      del ii
    rows=[]
    for f,shape,yy,xx,hh,ww,nv,err in windows:
      err=np.sqrt(err)
      rows.append(dict(map=Path(n).name,target_fraction=f,relative_aspect=shape,area_fraction=hh*ww/(h*w),area_mm2=hh*ww*sx*sy/1e6,
       n_windows=len(yy),median_error=np.median(err),p90_error=np.quantile(err,.90),max_error=err.max()))
    return dict(map=Path(n).name,n=h*w,width=w,height=h,xstep_um=sx,ystep_um=sy,analyzed=int(included.sum()),phase_minus1=int(counts[0]),phase0=int(counts[1]),phase1=int(counts[2]),phase2=int(counts[3]),eigenvalues=np.linalg.eigvalsh(ref).tolist()),rows
if __name__=='__main__':
    import json
    maps='HT0_XZ HT4_XZ HT9_XZ'.split()
    out=[]
    with zipfile.ZipFile('index_only.zip') as z:
      for key in maps:
        m,r=analyse(z,'all_stitched_ang_files/'+key+'_largearea_Mod.ang')
        print(json.dumps(m),flush=True); out.extend(r)
        pd.DataFrame(out).to_csv(os.getenv('OUTPUT_CSV','nist_sampling_results.csv'),index=False)
    print(pd.DataFrame(out).query('relative_aspect==1').to_string(index=False),flush=True)
