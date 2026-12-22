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
SRC=os.environ.get('SRC','old'); OUTD=R+os.environ.get('OUTD',('p3/img/' if SRC=='old' else 'p3/img3/')); os.makedirs(OUTD,exist_ok=True)
if SRC=='old':
    C=sorted(json.load(open(R+'p2/lmc_new_clean.json')),key=lambda c:c['mag']); LCD=R+'p2/lc/'
else:
    C=[dict(c,k=c['id'],mag=c['F146']) for c in json.load(open(R+'p3/cat3.json'))['cat']]; C=sorted(C,key=lambda c:c['mag']); LCD=R+'p3/lc3/'
if os.environ.get('IDS'):
    ids=json.load(open(os.environ['IDS'])); byid={c['k']:c for c in C}; sel=[byid[i] for i in ids if i in byid]
else: sel=[c for c in C if c['mag']<float(os.environ.get('MAGLIM','20.5'))][:int(os.environ.get('NC','24'))]
def frames(c):
    z=np.load(LCD+f"{c['k']}.npz"); t,f=z['t'],z['f']; ok=np.isfinite(f); t,f=t[ok],f[ok]; out={}
    for ep,(a,b) in (('A',(374,376)),('B',(362,363))):
        m=(t>a)&(t<b); tt,ff=t[m],f[m]
        if len(tt)<20: continue
        o=np.argsort(tt); tt,ff=tt[o],ff[o]; sm=ndimage.median_filter(ff,5,mode='nearest')
        base=np.median(sm); sig=1.4826*np.median(np.abs(np.diff(ff)))/np.sqrt(2)
        dep_s=base-sm.min(); dep_r=base-np.percentile(ff,0.5)
        mode='sustained' if dep_s>max(4*sig/np.sqrt(5)*1.25,0.5*dep_r) else 'outliers'
        if mode=='sustained':
            i0=int(np.argmin(sm)); i1=i0; i2=i0
            while i1>0 and sm[i1-1]<base-0.3*dep_s: i1-=1
            while i2<len(sm)-1 and sm[i2+1]<base-0.3*dep_s: i2+=1
            reg=np.arange(i1,i2+1); ine=reg[np.argsort(ff[reg])][:NF]; t1,t2=tt[i1],tt[i2]; tmin=tt[i0]
        else:
            ine=np.argsort(ff)[:NF]; t1=t2=tmin=tt[ine[0]]
        cand=np.where(((tt<t1-0.02)|(tt>t2+0.02))&(np.abs(ff-base)<2.5*sig))[0]
        if mode=='outliers': cand=np.setdiff1d(cand,ine)
        oute=cand[np.argsort(np.abs(tt[cand]-tmin))][:NF]
        rest=np.setdiff1d(cand,oute); out2=np.array([],int)
        if len(rest)>=NF:
            rng=np.random.default_rng(c['k']); s0=int(rng.integers(0,len(rest)-NF+1)); out2=rest[s0:s0+NF]
        pick=lambda ii:[E[int(np.argmin(np.abs(et-tt[i])))]['prefix'] for i in ii if np.min(np.abs(et-tt[i]))<3e-4]
        out[ep]=dict(mode=mode,dep=float(dep_s),dep_raw=float(dep_r),sig=float(sig),tmin=float(tmin),edge=bool(min(tmin-tt[0],tt[-1]-tmin)<0.01),
                     dur=float(t2-t1),in_=pick(ine),out=pick(oute),out2=pick(out2),lc_in=ff[ine].tolist(),lc_out=ff[oute].tolist())
    return out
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
T0=time.time(); LIM=float(os.environ.get('TLIM','520')); OUTF=OUTD+'meta.jsonl'; done=set()
if os.path.exists(OUTF): done={json.loads(l)['k'] for l in open(OUTF)}
todo=[c for c in sel if c['k'] not in done]; print('todo',len(todo),flush=True)
for c in todo:
    if time.time()-T0>LIM: print('time limit'); break
    F=frames(c); rec=dict(k=c['k'],mag=c['mag'],det=c['det'],detB=c['detB'],epochs={}); save={}
    jobs=[]
    for ep in F:
        cc=dict(c,det=c['det'] if ep=='A' else c['detB'])   # window B may fall on another detector
        jobs+=[(cc,p) for q in('in_','out','out2') for p in F[ep].get(q,[])]
    with cf.ThreadPoolExecutor(16) as ex: ST={s['pre']:s for s in ex.map(stamp,jobs)}
    for ep,info in F.items():
        e={k:info[k] for k in('mode','dep','dep_raw','sig','tmin','edge','dur')}; e['lc_in']=float(np.median(info['lc_in'])) if info['lc_in'] else None; e['lc_out']=float(np.median(info['lc_out'])) if info['lc_out'] else None
        for q in('in_','out','out2'):
            L=[ST[p] for p in info.get(q,[]) if 'data' in ST.get(p,{})]; e['n_'+q]=len(L)
            if L:
                save[f'{ep}_{q}']=stack(L).astype(np.float32); e['sat_'+q]=int(sum(np.any(s['dq'][H-2:H+3,H-2:H+3]&2) for s in L)); e['dcat_'+q]=float(np.median([s['dcat'] for s in L])); e['flux_'+q]=float(np.median([s['flux'] for s in L])); e['nb']=L[0]['nb'][:6]; e['xy']=(L[0]['x'],L[0]['y'])
        e['err']=[ST[p].get('err') for p in info.get('in_',[])+info.get('out',[]) if 'err' in ST.get(p,{})][:2]; rec['epochs'][ep]=e
    np.savez_compressed(OUTD+f"{c['k']}.npz",**save)
    open(OUTF,'a').write(json.dumps(rec,default=float)+'\n')
print('done now',sum(1 for _ in open(OUTF)),'elapsed',round(time.time()-T0),flush=True)
