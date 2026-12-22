"""Step 1: image-level check of the brightest new EB candidates in Roman WFI L2 (program 1018 F146).
For each candidate and epoch: in-eclipse frames (lowest smoothed flux) and nearby out-of-eclipse frames chosen from our light curve,
mapped to exposures; 41x41 cutouts of data+dq (checked range reads), registered on the catalogue x,y; median in/out stacks;
difference = out - in. Metrics: offset of the difference-image peak from the target, PSF-likeness, depth from the images,
DQ flags (saturation / jump) in the core, per-frame aperture dips, catalogue neighbours <1.5". Output p3/img/<k>.npz + imgcheck.json."""
import os,sys
import sys,json,os,concurrent.futures as cf,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','search')); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','search'))
from asdf_cut import L2File,BASE
from rcat import fetch
from scipy import ndimage
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); H=20; NF=int(os.environ.get('NF','5'))
E=json.load(open(R+'p3/img/expmeta.json')); et=np.array([e['t'] for e in E])
SRC='x'; OUTD=R+'p4/img_ext/'; os.makedirs(OUTD,exist_ok=True)
sel=json.load(open(R+'p4/ext_sample.json'))
def stamp(args):
    c,pre=args
    det=f"wfi{c['det']:02d}"
    for a in range(3):
        try:
            cat=fetch('1018',f'{pre}_{det}_f146_cat.parquet',['ra_psf','dec_psf','x_psf','y_psf','psf_flux'])
            cd=np.cos(np.radians(c['dec'])); d=np.hypot((cat['ra_psf']-c['ra'])*cd,cat['dec_psf']-c['dec'])*3600
            j=int(np.nanargmin(d)); x,y=float(cat['x_psf'][j]),float(cat['y_psf'][j])
            nb=[(float(d[k]),float(cat['x_psf'][k]-x),float(cat['y_psf'][k]-y),float(-2.5*np.log10(max(cat['psf_flux'][k],1e-3)/cat['psf_flux'][j]))) for k in np.where(d<1.5)[0] if k!=j]
            f=L2File(f'{BASE}/1018/L2/{pre}_{det}_f146_cal.asdf'); xi,yi=int(round(x)),int(round(y))
            S={}
            for nm in ('data','dq'):
                rows=f.rows(nm,yi-H,yi+H+1); y0=yi-H
                st=np.full((2*H+1,2*H+1),np.nan if nm=='data' else 1,np.float64)
                ny,nx=rows.shape; xs0=max(0,xi-H); xs1=min(nx,xi+H+1)
                r0=max(0,y0)-y0
                st[r0:r0+rows.shape[0],xs0-(xi-H):xs1-(xi-H)]=rows[:,xs0:xs1]
                S[nm]=st
            return dict(pre=pre,x=x,y=y,dcat=float(d[j]),flux=float(cat['psf_flux'][j]),nb=nb,data=S['data'],dq=S['dq'].astype(np.int64))
        except Exception as e: err=str(e)[:100]
    return dict(pre=pre,err=err)
def stack(L):
    A=[]
    for s in L:
        im=s['data'].copy(); bad=(s['dq']&3)>0; im[bad]=np.nan
        im-=np.nanmedian(np.r_[im[:4].ravel(),im[-4:].ravel(),im[:,:4].ravel(),im[:,-4:].ravel()])
        dx,dy=s['x']-round(s['x']),s['y']-round(s['y'])
        msk=~np.isfinite(im); sh=ndimage.shift(np.where(msk,0,im),(-dy,-dx),order=1,mode='nearest'); mm=ndimage.shift(msk.astype(float),(-dy,-dx),order=1)>0.3
        sh[mm]=np.nan; A.append(sh)
    return np.nanmedian(np.array(A),0) if A else None
def moments(im,cx,cy,r=4):
    yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; m=(np.hypot(xx-cx,yy-cy)<=r)&np.isfinite(im); w=np.clip(im[m],0,None)
    if w.sum()<=0: return np.nan,np.nan,np.nan
    mx=(w*xx[m]).sum()/w.sum(); my=(w*yy[m]).sum()/w.sum(); s2=(w*((xx[m]-mx)**2+(yy[m]-my)**2)).sum()/w.sum()
    return mx,my,np.sqrt(s2/2)
def ap(im,r=3):
    yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; return np.nansum(im[np.hypot(xx-H,yy-H)<=r])

import time
T0=time.time(); LIM=float(os.environ.get('TLIM','500')); OUTF=OUTD+'meta.jsonl'; done=set()
if os.path.exists(OUTF): done={json.loads(l)['k'] for l in open(OUTF)}
todo=[c for c in sel if c['k'] not in done]; print('todo',len(todo),flush=True)
tA=np.array([e['t'] for e in E]); iA=np.where(tA>370)[0]; iA=iA[np.argsort(tA[iA])]
def pick(c,t0,D,rng):   # five frames nearest the centre; ten spread frames outside +-max(D,1.5h); later the five brightest by catalogue flux are the reference
    t=tA[iA]; ine=iA[np.argsort(np.abs(t-t0))[:5]]; far=iA[np.abs(t-t0)>max(D,1.5/24)]; return [E[i]['prefix'] for i in ine],[E[i]['prefix'] for i in rng.choice(far,10,replace=False)]
for c in todo:
    if time.time()-T0>LIM: print('time limit'); break
    rng=np.random.default_rng(int(c['k'][1:])); a,b=pick(c,c['t0']-2461000,c['D'],rng)
    nul=[E[i]['prefix'] for i in rng.choice(iA,1)]; 
    with cf.ThreadPoolExecutor(12) as ex: ST={s['pre']:s for s in ex.map(stamp,[(c,p) for p in a+b])}
    Li=[ST[p] for p in a if 'data' in ST[p]]; Lo=sorted([ST[p] for p in b if 'data' in ST[p]],key=lambda s:-s['flux'])
    rec=dict(c,n_in=len(Li),n_out=len(Lo),flux_in=[s['flux'] for s in Li],flux_out=[s['flux'] for s in Lo],dcat=float(np.median([s['dcat'] for s in Li+Lo])) if Li+Lo else None,nb=Li[0]['nb'][:6] if Li else None,sat=int(sum(np.any(s['dq'][H-2:H+3,H-2:H+3]&2) for s in Li+Lo[:5])))
    if len(Li)>=3 and len(Lo)>=8: np.savez_compressed(OUTD+c['k']+'.npz',A_in_=stack(Li).astype(np.float32),A_out=stack(Lo[:5]).astype(np.float32),A_out2=stack(Lo[5:]).astype(np.float32))
    open(OUTF,'a').write(json.dumps(rec,default=float)+'\n')
print('done now',sum(1 for _ in open(OUTF)),'elapsed',round(time.time()-T0),flush=True)
