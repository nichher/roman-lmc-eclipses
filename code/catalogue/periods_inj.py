"""Independent period calibration: the same PDM (A+B, no 1006) on injected eclipses that pass the full catalogue chain;
reliability (best P in {P, P/2, 2P}) vs contrast and vs true period. Threshold chosen here, then applied unchanged to OGLE ECL."""
import os,sys
import json,glob,numpy as np,sys
sys.argv=[sys.argv[0]]
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')
src=open(R+'code/periods3.py').read(); exec(src[src.index('T0=350.0'):src.index('harm=lambda')])
harm=lambda a,b,tol=0.01:any(abs(a/b/m-1)<tol for m in (0.5,1,2))
Z=np.load(R+'p3/ebinj_chain.npz'); cat=Z['st_catalogue']
rows=[]
for f in sorted(glob.glob(R+'p3/res4/*/o/1018_*/ebinj.json')):
    d=json.load(open(f)); 
    for k in range(len(d['P'])): rows.append((f,k,d['P'][k]))
idx=np.where(cat)[0]; rng=np.random.default_rng(3); idx=np.sort(rng.choice(idx,min(600,len(idx)),replace=False))
ZC={}
def getz(f):
    if f not in ZC: z0=np.load(f.replace('ebinj.json','ebinj_lc.npz')); ZC.clear(); ZC[f]={k:z0[k] for k in z0.files}
    return ZC[f]
def one(i):
    f,k,Pt=rows[i]; z=getz(f)
    t=np.r_[z['t0'],z['t1']]-2461000; fl=np.r_[z['lc0'][k],z['lc1'][k]].astype(float); m=np.isfinite(fl); t,fl=t[m],fl[m]
    s=np.empty(len(t))
    for a,b in ((374,376),(362,363)):
        mm=(t>a)&(t<b); s[mm]=1.4826*np.median(np.abs(np.diff(fl[mm])))/np.sqrt(2)
    P,th=pdm(t,fl,np.maximum(s,1e-4)); o=np.argsort(th); best=P[o[0]]
    comp=next((j for j in o[1:] if not harm(P[j],best) and abs(np.log(P[j]/best))>0.002),None)
    return dict(P=Pt,best=float(best),contrast=float(th[comp]-th[o[0]]) if comp is not None else 1.0,ok=bool(harm(best,Pt)),exact=bool(abs(best/Pt-1)<0.01))
from multiprocessing import Pool
with Pool(3) as p: res=p.map(one,idx.tolist(),chunksize=10)
json.dump(res,open(R+'p3/periods_inj.json','w'))
from scipy.stats import beta
J=lambda k,n:[beta.ppf(0.025,k+.5,n-k+.5) if k else 0,beta.ppf(0.975,k+.5,n-k+.5) if k<n else 1]
r=np.array([[x['P'],x['contrast'],x['ok'],x['exact']] for x in res])
print('injections',len(r),'overall right',int(r[:,2].sum()))
for c in (0.0,0.005,0.01,0.015,0.02,0.03):
    m=r[:,1]>=c; k=int(r[m,2].sum()); n=int(m.sum()); print(f'contrast>={c}: {k}/{n} ({k/max(n,1):.2f}, CI {np.round(J(k,n),2)}) exactP {int(r[m,3].sum())}')
for a,b in ((0.25,0.5),(0.5,1),(1,2),(2,5),(5,30)):
    m=(r[:,0]>=a)&(r[:,0]<b)&(r[:,1]>=0.015); print(f'  P {a}-{b} (contrast>=0.015): {int(r[m,2].sum())}/{int(m.sum())}')
