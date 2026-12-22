"""Grade the new image stacks with the draft's fixed criterion (offset<0.1", PSF corr>0.6, S/N>10), in the CORRECT detector for each window, then measure
the validator itself: false-positive rate on no-dip stacks (out vs out2) and recall on dips injected into those same stacks at the light-curve depth."""
import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *; from scipy import ndimage; from scipy.stats import beta
H=20; yy,xx=np.mgrid[:41,:41]; rr=np.hypot(xx-H,yy-H)
Jf=lambda k,n:f"{k}/{n} = {k/n:.2f} ({beta.ppf(.025,k+.5,n-k+.5) if k else 0:.2f}-{beta.ppf(.975,k+.5,n-k+.5) if k<n else 1:.2f})" if n else '0/0'
def mom(im,cx,cy,r):
    m=(np.hypot(xx-cx,yy-cy)<=r)&np.isfinite(im); w=np.clip(im[m],0,None)
    return ((w*xx[m]).sum()/w.sum(),(w*yy[m]).sum()/w.sum()) if w.sum()>0 else (np.nan,np.nan)
ap=lambda im,r=3:np.nansum(im[rr<=r])
def grade(si,so):
    df=so-si; sm=ndimage.gaussian_filter(np.nan_to_num(df),1.0); py,px=np.unravel_index(np.argmax(np.where(rr<=6,sm,-np.inf)),sm.shape); mx,my=mom(df,px,py,3); ox,oy=mom(so,H,H,3)
    if not np.isfinite(mx+ox): return dict(off=9,corr=-1,sn=0,ok=False)
    m5=rr<=5; a=ndimage.shift(np.nan_to_num(df),(H-my,H-mx),order=1); b=ndimage.shift(np.nan_to_num(so),(H-oy,H-ox),order=1); c=float(np.corrcoef(a[m5],b[m5])[0,1])
    q=df[rr>8]; nz=1.4826*np.nanmedian(np.abs(q-np.nanmedian(q))); sn=float(ap(df)/(nz*np.sqrt(np.pi*9))); off=float(np.hypot(mx-H,my-H)*.11); return dict(off=off,corr=c,sn=sn,ok=bool(off<.1 and c>.6 and sn>10))
def epsf(files,keys):
    L=[]
    for f in files:
        z=np.load(f)
        for k in keys:
            if k in z.files:
                s=z[k]; t=ap(s)
                if np.isfinite(s).all() and t>0: L.append(s/t)
    e=np.nanmedian(np.array(L),0); e=np.where(rr<=6,e-np.median(e[(rr>6)&(rr<8)]),0); return e/ap(e),len(L)
if __name__=='__main__':
    import os
    C={c['id']:c for c in json.load(open(R+'p3/cat3.json'))['cat']}; r50=json.load(open(R+'p3/rand50_ids.json')); V=json.load(open(R+'p3/img50/visual.json')); X16=[x['id'] for x in json.load(open(P+'xmatch_r0.3.json')) if x['level']==0]; ours_=set(x['id'] for x in ours())
    M=[json.loads(l) for l in open(P+'img/meta.jsonl')]; M={m['k']:m for m in M}; PS,nps=epsf([P+f'img/{k}.npz' for k in M if M[k]['mag']<21.3 and not any(M[k]['epochs'][e].get('sat_out') for e in M[k]['epochs'])],('A_out','B_out')); print('stars graded',len(M),'ePSF stamps',nps)
    G={}
    for k,m in M.items():
        z=np.load(P+f'img/{k}.npz'); g={}
        for ep in 'AB':
            e=m['epochs'].get(ep,{}); u={}
            if f'{ep}_in_' in z.files and f'{ep}_out' in z.files:
                u['real']=grade(z[f'{ep}_in_'],z[f'{ep}_out'])
                if f'{ep}_out2' in z.files:
                    o,o2=z[f'{ep}_out'],z[f'{ep}_out2']; u['null']=grade(o2,o); d=1-e['lc_in']/e['lc_out'] if e.get('lc_in') and e.get('lc_out') else np.nan; u['d']=d
                    f0=C[k]['F146']; fx=ap(o) if ap(o)>0 else np.nan
                    # star flux in stack units from the ePSF amplitude (least squares inside r<=2), so neighbours do not inflate the injected dip
                    m2=rr<=2; A_=np.c_[PS[m2],np.ones(m2.sum())]; amp=np.linalg.lstsq(A_,np.nan_to_num(o[m2]),rcond=None)[0][0]; u['inj']=grade(o2-d*amp*PS,o) if np.isfinite(d) else None
                u['sat']=e.get('sat_out',0)+e.get('sat_in_',0)
            g[ep]=u
        G[k]=g
    json.dump(G,open(P+'grades.json','w'),default=float)
    ok=lambda k,ep,w:bool((G[k][ep].get(w) or {}).get('ok'))
    def tab(ids,lab):
        ids=[k for k in ids if k in G]; n=len(ids)
        if not n: return
        a=[ok(k,'A','real') for k in ids]; b=[ok(k,'B','real') for k in ids]; print(f'{lab}: A {Jf(sum(a),n)} | B {Jf(sum(b),n)} | any {Jf(sum(x or y for x,y in zip(a,b)),n)} | both {Jf(sum(x and y for x,y in zip(a,b)),n)}')
        for ep in 'AB':
            h=[k for k in ids if G[k][ep].get('inj')]; print(f'     {ep}: false-positive on no-dip stacks {Jf(sum(ok(k,ep,"null") for k in h),len(h))}; recall on injected dips {Jf(sum(ok(k,ep,"inj") for k in h),len(h))}')
        h=[k for k in ids if G[k]['A'].get('inj') and G[k]['B'].get('inj')]; print('     both windows injected:',Jf(sum(ok(k,'A','inj') and ok(k,'B','inj') for k in h),len(h)),' any:',Jf(sum(ok(k,'A','inj') or ok(k,'B','inj') for k in h),len(h)))
    tab(r50,'random 50'); tab([k for k in r50 if C[k]['F146']<22],'  F146<22'); tab([k for k in r50 if C[k]['F146']>=22],'  F146>=22'); tab([k for k in r50 if C[k]['gold']],'  gold'); tab([k for k in r50 if not C[k]['gold']],'  not gold'); tab([k for k in r50 if V[str(k)].startswith('EB')],'  eye: eclipse'); tab([k for k in r50 if not V[str(k)].startswith('EB')],'  eye: not eclipse')
    tab([k for k in G if C[k].get('ocvs_cls')=='ecl'],'OGLE EBs'); tab([k for k in G if k in ours_ and k not in r50 and k not in X16],'further random ours'); tab([k for k in G if k in ours_ and (k in r50 or k not in X16)],'all random ours'); tab(X16,'16 unlisted')
    L=np.load(P+'ext_flags.npz'); nx=dict(zip(L['id'].tolist(),L['L'].sum(1).tolist()))
    for a,b in((0,0),(1,1),(2,2),(3,4)): tab([k for k in G if k in ours_ and (k in r50 or k not in X16) and a<=nx[k]<=b],f'ours listed as eclipsing by {a}-{b} teams')
    for k in r50+X16:
        if k in G and not(ok(k,'A','real') and ok(k,'B','real')): print(k,round(C[k]['F146'],1),'eye',V.get(str(k),'-'),'ext',nx[k],{ep:({q:round(v,2) for q,v in G[k][ep]['real'].items()},'inj' if ok(k,ep,'inj') else 'NOinj') for ep in 'AB' if 'real' in G[k][ep]})
