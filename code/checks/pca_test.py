"""Does a bright star sit in its own common-mode (PCA) template? Rebuild the window-A detrending for ONE detector with the bright stars only
(production recipe: 3 components, all-finite bright quarter, clipped coefficient fit), then (a) production modes, (b) modes without any star that varies
(>4x the median rms at its magnitude, or in our detection list), and compare box SNR/depth of detections in the template; plus injected dips put INTO the template star itself."""
import os,sys
import sys,json,time,os,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','search')); from rcat import fetch
from scipy.spatial import cKDTree
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); det=int(sys.argv[1]); cd=np.cos(np.radians(-69.55)); LIMF=10**(0.4*(31.4-21.6)); CK=R+f'p4/pca_{det}.npz'
E=json.load(open(R+'p3/img/expmeta.json')); E=sorted([e for e in E if e['t']>370],key=lambda e:e['t']); T0=time.time()
def one(e):
    for _ in range(3):
        try:
            c=fetch('1018',f"{e['prefix']}_wfi{det:02d}_f146_cat.parquet",['ra_psf','dec_psf','psf_flux','psf_flags']); f=c['psf_flux']; m=np.isfinite(f)&(f>LIMF*0.35)&np.isfinite(c['ra_psf'])&np.isfinite(c['dec_psf'])
            return c['ra_psf'][m],c['dec_psf'][m],f[m].astype(np.float32),c['psf_flags'][m]
        except Exception as x: err=x
    return None
if not os.path.exists(CK):
    r0=one(E[len(E)//2]); s=(r0[3]==0)&(r0[2]>LIMF); ra,de=r0[0][s],r0[1][s]; T=cKDTree(np.c_[ra*cd,de]); F=np.full((s.sum(),len(E)),np.nan,np.float32); done=np.zeros(len(E),bool); PT=CK.replace('.npz','_part.npy')
    if os.path.exists(PT): F=np.load(PT); done=np.isfinite(F).mean(0)>.3
    todo=[i for i in range(len(E)) if not done[i]]
    for a in range(0,len(todo),24):
        if time.time()-T0>480: np.save(PT,F); print('partial',np.isfinite(F).mean(0).astype(bool).sum()); sys.exit()
        with cf.ThreadPoolExecutor(12) as ex: L=list(ex.map(lambda i:one(E[i]),todo[a:a+24]))
        for i,c in zip(todo[a:a+24],L):
            if c is None: continue
            d,j=T.query(np.c_[c[0]*cd,c[1]],distance_upper_bound=.08/3600); m=np.isfinite(d); o=np.argsort(d[m])[::-1]; src=np.where(m)[0][o]; F[j[m][o],i]=np.where(c[3][src]==0,c[2][src],np.nan)
    np.savez_compressed(CK,F=F,ra=ra,de=de,t=[e['t'] for e in E]); 
    if os.path.exists(PT): os.remove(PT)
print('ready',round(time.time()-T0))
z=np.load(CK); F=z['F'].astype(float); tt=np.array(z['t']); ra,de=z['ra'],z['de']; cov=np.isfinite(F).mean(1); med=np.nanmedian(F,1); mag=31.4-2.5*np.log10(med)
lim=json.load(open(R+'p4/pca_lim.json'))[f'{det}_0']; br=np.where((cov>.8)&(mag<lim))[0]; br=br[np.argsort(-med[br])][5:]; zp=np.nanmedian(F[br]/med[br,None],0); fm=np.isfinite(F[cov>.8]).mean(0); zr=np.abs(zp-np.nanmedian(zp))/(1.4826*np.nanmedian(np.abs(zp-np.nanmedian(zp)))+1e-9); good=(fm>.7)&(zr<6)
def norm(F): X=(F/zp/np.nanmedian(F,1)[:,None])[:,good]-1; return X
X=norm(F); t=tt[good]; rm=1.4826*np.nanmedian(np.abs(X-np.nanmedian(X,1)[:,None]),1); sd=np.nanstd(X,1)
def modes(idx,X=X):
    B=X[idx]; B=B[np.isfinite(B).all(1)]; u,s,v=np.linalg.svd(B-B.mean(1,keepdims=True),full_matrices=False); return v[:3],s,u
def det_(X,V):
    Xz=np.where(np.isfinite(X),X,0); c=(Xz@V.T)/np.maximum(np.isfinite(X).astype(float)@(V.T**2),1e-9)
    for _ in range(3):
        r=X-c@V; sg=1.4826*np.nanmedian(np.abs(r-np.nanmedian(r,1,keepdims=True)),1,keepdims=True); w=(np.isfinite(r)&(r>-3*sg)&(r<5*sg)).astype(float); c=((Xz*w)@V.T)/np.maximum(w@(V.T**2),1e-9)
    Y=X-c@V+1; return Y/np.nanmedian(Y,1)[:,None]
def snr(Y):
    q=np.nanpercentile(Y,[80,95],axis=1); s=np.maximum((q[1]-q[0])/.8035,1e-5); b=q[0]-.8416*s; Z=1-Y/b[:,None]; best=np.zeros(len(Y)); dep=np.zeros(len(Y))
    fin=np.isfinite(Z); CZ=np.cumsum(np.c_[np.zeros(len(Y)),np.where(fin,Z,0)],1); CN=np.cumsum(np.c_[np.zeros(len(Y)),fin],1)
    for D in(.5,1,2):
        j0=np.arange(len(t)); j1=np.searchsorted(t,t+D/24); n=CN[:,j1]-CN[:,j0]; m=np.where(n>=3,(CZ[:,j1]-CZ[:,j0])/np.maximum(n,1),0); x=m*np.sqrt(n)/s[:,None]; k=x.argmax(1); v=x[np.arange(len(Y)),k]; u=v>best; best[u]=v[u]; dep[u]=m[np.arange(len(Y)),k][u]
    return best,dep
V0,s0,u0=modes(br); C=json.load(open(R+'p3/cat3.json'))['cat']; TT=cKDTree(np.c_[ra*cd,de]); d,j=TT.query([[c['ra']*cd,c['dec']] for c in C if c['det']==det]); cc=[c for c in C if c['det']==det]; hit=[(c,k) for c,e,k in zip(cc,d,j) if e*3600<.15]
bins=np.digitize(mag,np.arange(15,22,.5)); mr=np.array([np.median(sd[br][bins[br]==b]) if (bins[br]==b).any() else 1 for b in range(20)])
quiet=br[(sd[br]<2*mr[bins[br]])]; V1,s1,u1=modes(quiet); full=br[np.isfinite(X[br]).all(1)]
print('template stars',len(br),'all-finite (used)',len(full),'quiet used',np.isfinite(X[quiet]).all(1).sum()); print('singular values prod',s0[:6].round(2),'quiet',s1[:6].round(2)); lev=(u0[:,:3]**2); print('largest single-star share of modes 1-3',lev.max(0).round(3)); print('subspace overlap (cosines) prod vs quiet',np.linalg.svd(V0@V1.T)[1].round(3))
use=np.array(sorted({k for c,k in hit if c['clean']})); A0=det_(X[use],V0); A1=det_(X[use],V1); (n0,d0),(n1,d1)=snr(A0),snr(A1); (nr,dr)=snr(X[use]+1); inb=np.isin(use,full)
for lab,m in(('in template',inb),('not in template',~inb)): print(lab,m.sum(),'SNR ratio prod/quiet median',np.median(n0[m]/n1[m]).round(3) if m.any() else '','5-95%',np.percentile(n0[m]/n1[m],[5,95]).round(3) if m.any() else '','depth ratio',np.median(d0[m]/d1[m]).round(3) if m.any() else '','min depth ratio',(d0[m]/d1[m]).min().round(3) if m.any() else '','crossing 15:',int(((n0[m]<15)&(n1[m]>=15)).sum()),int(((n0[m]>=15)&(n1[m]<15)).sum()))
# inject into the template star itself (what the draft's injections did not do)
rng=np.random.default_rng(5); q=rng.choice(quiet[np.isfinite(X[quiet]).all(1)],60,replace=False); out=[]
for k in q:
    dep=10**rng.uniform(-1.3,-.3); D=rng.uniform(1.5,6)/24; tc=rng.uniform(t[0]+.1,t[-1]-.1); M=1-dep*np.clip((1-np.abs(t-tc)/(D/2))/.3,0,1); xi=(1+X[k])*M; xi=xi/np.nanmedian(xi)-1
    B=X[full].copy(); w=np.where(full==k)[0]; B[w]=xi; _,_,v=np.linalg.svd(B-B.mean(1,keepdims=True),full_matrices=False); a=snr(det_(xi[None],v[:3])); b=snr(det_(xi[None],V0)); out.append((dep,D*24,mag[k],a[0][0]/b[0][0],a[1][0]/b[1][0],a[0][0],b[0][0]))
    if time.time()-T0>540: break
out=np.array(out); print('self-injected',len(out),'SNR in-own-template / draft-style: median',np.median(out[:,3]).round(3),'5%',np.percentile(out[:,3],5).round(3),'min',out[:,3].min().round(3),'depth ratio median',np.median(out[:,4]).round(3),'min',out[:,4].min().round(3),'lost at 15:',int(((out[:,5]<15)&(out[:,6]>=15)).sum())); print('DONE',round(time.time()-T0))
