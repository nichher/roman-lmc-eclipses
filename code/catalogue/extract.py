"""Forced extraction of catalog photometry at fixed positions from public L4 per-exposure catalogs.
usage: extract.py PROG NAMES.txt POS.json OUTDIR  -> OUTDIR/<prog>_<det>_<filt>.npz per chunk (resumable)
Per frame: match targets within 0.15"; frame zero point = median log flux ratio of all sources (0.1" match) vs the chunk's
first good frame (sources 17<mag<21); also records x,y, flags and, from the reference frame, brighter neighbours within 1.5"."""
import os,sys
import sys,os,re,json,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.environ.get('RTS',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','search')))
from rcat import fetch
from scipy.spatial import cKDTree
prog,names,posf,out=sys.argv[1:5]; os.makedirs(out,exist_ok=True)
P=json.load(open(posf)); ra=np.array([p['ra'] for p in P]); de=np.array([p['dec'] for p in P])
cd=np.cos(np.radians(np.median(de))); TP=cKDTree(np.c_[ra*cd,de])
ns=[l.strip() for l in open(names) if l.strip()]
chunks={}
for n in ns:
    m=re.search(r'_wfi(\d\d)_(f\d+)_cat',n); chunks.setdefault((int(m.group(1)),m.group(2)),[]).append(n)
COLS=['ra_psf','dec_psf','psf_flux','psf_flux_err','psf_flags','x_psf','y_psf']
def get(n):
    for a in range(3):
        try: return fetch(prog,n,COLS)
        except Exception as e: err=e
    return None
for (det,filt),L in sorted(chunks.items(),reverse=os.environ.get('REVERSE')=='1'):
    of=f'{out}/{prog}_{det}_{filt}.npz'
    if os.path.exists(of): continue
    with cf.ThreadPoolExecutor(8) as ex: c20=[c for c in ex.map(get,L[:min(len(L),12)]) if c is not None]
    ref=max(c20,key=lambda c:len(c['ra_psf'])); del c20
    TH=int(os.environ.get("EXT_THREADS","24")); ok=np.isfinite(ref['ra_psf'])&np.isfinite(ref['psf_flux'])&(ref['psf_flux']>0)
    rr,rd,rf=ref['ra_psf'][ok],ref['dec_psf'][ok],ref['psf_flux'][ok]; TR=cKDTree(np.c_[rr*cd,rd])
    mg=31.4-2.5*np.log10(rf); sel=(mg>17)&(mg<21)
    # targets in this chunk (present in ref)
    d,i=TR.query(np.c_[ra*cd,de],distance_upper_bound=0.15/3600); tin=np.isfinite(d)
    nb=np.zeros(len(P),int); nbf=np.zeros(len(P))
    for k in np.where(tin)[0]:
        j=TR.query_ball_point([ra[k]*cd,de[k]],1.5/3600); j=[x for x in j if x!=i[k]]
        if j: nb[k]=sum(rf[x]>0.1*rf[i[k]] for x in j); nbf[k]=max(rf[x] for x in j)/rf[i[k]]
    T=[];F=np.full((len(L),len(P)),np.nan,np.float32);E=F.copy();X=F.copy();Y=F.copy();FL=np.zeros((len(L),len(P)),np.int16);ZP=[]
    def red(c):
        return c
    ex=cf.ThreadPoolExecutor(TH); a=-1
    def batched(L):
        for k in range(0,len(L),TH*2):
            for c in ex.map(get,L[k:k+TH*2]): yield c
    for c in batched(L):
        if c is None: continue
        a+=1
        T.append(c['meta']['start_time']+'|'+c['meta']['exposure_time'])
        g=np.isfinite(c['ra_psf'])&np.isfinite(c['psf_flux'])&(c['psf_flux']>0)
        cr,cdd,cf_=c['ra_psf'][g],c['dec_psf'][g],c['psf_flux'][g]
        TC=cKDTree(np.c_[cr*cd,cdd])
        dd,ii=TC.query(np.c_[rr[sel]*cd,rd[sel]],distance_upper_bound=0.1/3600); m=np.isfinite(dd)
        zp=np.median(np.log(cf_[ii[m]]/rf[sel][m])) if m.sum()>50 else np.nan; ZP.append(zp)
        dt,it=TC.query(np.c_[ra*cd,de],distance_upper_bound=0.15/3600); mt=np.isfinite(dt)
        F[a,mt]=cf_[it[mt]]*np.exp(-zp); E[a,mt]=c['psf_flux_err'][g][it[mt]]*np.exp(-zp)
        X[a,mt]=c['x_psf'][g][it[mt]]; Y[a,mt]=c['y_psf'][g][it[mt]]; FL[a,mt]=c['psf_flags'][g][it[mt]]
    ex.shutdown(); n=a+1; F,E,X,Y,FL=F[:n],E[:n],X[:n],Y[:n],FL[:n]
    o=np.argsort(T); T=list(np.array(T)[o]); ZP=list(np.array(ZP)[o]); F,E,X,Y,FL=F[o],E[o],X[o],Y[o],FL[o]
    keep=np.where(tin|np.any(np.isfinite(F),0))[0]
    np.savez_compressed(of,t=np.array(T),zp=np.array(ZP),idx=keep,F=F[:,keep],E=E[:,keep],X=X[:,keep],Y=Y[:,keep],FL=FL[:,keep],nb=nb[keep],nbf=nbf[keep])
    print(prog,det,filt,n,'targets',len(keep),flush=True)
