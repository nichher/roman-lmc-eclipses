"""Periods for catalogue v3: PDM (40 phase bins) over 1018 A+B, plus 1006 (8 filters, Nov 9-10) where the star was in the
earlier forced-photometry list. Calibrated on OGLE ECL stars in the catalogue: 'unique' if contrast (theta_alt-theta_best) exceeds
the threshold at which >=90% of OGLE periods are right (P, P/2 or 2P)."""
import os,sys
import json,numpy as np,os
from scipy.spatial import cKDTree
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); cd=np.cos(np.radians(-69.55))
D=json.load(open(R+'p3/cat3.json')); cat=D['cat']
Pog={}
for l in open(R+'dl_ocvs/ogle_ecl_box.tsv').read().split('\n')[3:]:
    p=l.split('\t')
    if len(p)>4 and p[0].strip():
        try: Pog[p[0].strip()]=float(p[3])
        except ValueError: pass
T0=350.0
def pdm(t,f,s,Pmin=0.1,Pmax=30.0,nb=40):
    Tb=t.max()-t.min(); P=[Pmin]
    while P[-1]<Pmax: P.append(P[-1]*(1+0.004*P[-1]/Tb))
    P=np.array(P); w=1/s**2; tot=np.sum(w*(f-np.average(f,weights=w))**2); th=np.empty(len(P)); n=len(t)
    for a in range(0,len(P),1500):
        pp=P[a:a+1500]; m=len(pp)
        b=((((t[None,:]-T0)/pp[:,None])%1)*nb).astype(np.int64)+np.arange(m)[:,None]*nb
        sw=np.bincount(b.ravel(),np.tile(w,m),m*nb).reshape(m,nb); sf=np.bincount(b.ravel(),np.tile(w*f,m),m*nb).reshape(m,nb); sff=np.bincount(b.ravel(),np.tile(w*f*f,m),m*nb).reshape(m,nb)
        th[a:a+m]=np.sum(sff-np.where(sw>0,sf**2/np.maximum(sw,1e-30),0),1)/tot
    return P,th
harm=lambda a,b,tol=0.01:any(abs(a/b/m-1)<tol for m in (0.5,1,2))
def one(c):
    z=np.load(R+f"p3/lc3/{c['id']}.npz"); t,f=z['t'],z['f']; ok=np.isfinite(f); t,f=t[ok],f[ok]; s=np.empty(len(t))
    for lo,hi in ((374,376),(362,363)):
        m=(t>lo)&(t<hi)
        if m.sum()>5: s[m]=1.4826*np.median(np.abs(np.diff(f[m])))/np.sqrt(2)
    n06=0
    fn6=R+f"p3/lc1006/{c['id']}.npz"
    if os.environ.get('USE1006','1')=='1' and os.path.exists(fn6):
        zz=np.load(fn6)
        for b in np.unique(zz['b']):
            m=zz['b']==b; f6=zz['f'][m]; sg=max(1.4826*np.median(np.abs(np.diff(f6)))/np.sqrt(2),1e-3)
            t=np.r_[t,zz['t'][m]]; f=np.r_[f,f6]; s=np.r_[s,np.full(m.sum(),sg)]; n06+=int(m.sum())
    P,th=pdm(t,f,np.maximum(s,1e-4)); o=np.argsort(th); best=P[o[0]]
    comp=next((k for k in o[1:] if not harm(P[k],best) and abs(np.log(P[k]/best))>0.002),None)
    r=dict(P_best=float(best),contrast=float(th[comp]-th[o[0]]) if comp is not None else 1.0,P_alt=float(P[comp]) if comp is not None else None,n06=n06)
    if c.get('ocvs') in Pog: r['P_ogle']=Pog[c['ocvs']]; r['correct']=bool(harm(best,Pog[c['ocvs']]))
    return str(c['id']),r
todo=[c for c in cat if c.get('sustained') and not c.get('scatter') and ((c['new'] and c['clean'] and c['eb_like']) or c.get('ocvs') in Pog)]
print('todo',len(todo),flush=True)
from multiprocessing import Pool
with Pool(3) as pool: out=dict(pool.map(one,todo,chunksize=8))
K=[r for r in out.values() if 'P_ogle' in r]
print('stars',len(out),'OGLE ECL with P',len(K),'correct (P,P/2,2P)',sum(r['correct'] for r in K))
thr=None
for x in (0.005,0.01,0.015,0.02,0.03,0.05,0.08):
    k=[r for r in K if r['contrast']>=x]
    print(f'  contrast>={x}: {sum(r["correct"] for r in k)}/{len(k)} correct; new stars passing {sum(1 for kk,r in out.items() if "P_ogle" not in r and r["contrast"]>=x)}')
    if thr is None and len(k)>=5 and sum(r['correct'] for r in k)>=0.9*len(k): thr=x
print('threshold',thr)
json.dump(dict(threshold=thr,stars=out),open(R+os.environ.get('POUT','p3/periods3.json'),'w'),indent=0)
