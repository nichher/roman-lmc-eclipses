"""Period threshold from injections (independent), applied unchanged to OGLE ECL (A+B PDM, periods3_no1006) and to candidates."""
import os,sys
import json,numpy as np
from scipy.stats import ks_2samp
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); I=json.load(open(R+'p3/periods_inj.json'))
r=np.array([[x['P'],x['contrast'],x['ok']] for x in I])
thr=None
for c in (0.005,0.01,0.015,0.02,0.025,0.03,0.04,0.05):
    m=r[:,1]>=c
    if m.sum()>=30 and r[m,2].mean()>=0.9: thr=c; break
thr=thr or 0.03
m=r[:,1]>=thr
out=dict(threshold=thr,inj_all=[int(r[:,2].sum()),len(r)],inj_thr=[int(r[m,2].sum()),int(m.sum())],
         inj_byP=[(f"{a}-{b}",int(r[m&(r[:,0]>=a)&(r[:,0]<b),2].sum()),int((m&(r[:,0]>=a)&(r[:,0]<b)).sum())) for a,b in ((0.25,0.5),(0.5,1),(1,2),(2,5),(5,30))])
P0=json.load(open(R+'p3/periods3_no1006.json'))['stars']; P1=json.load(open(R+'p3/periods3.json'))['stars']
K=[v for v in P0.values() if 'P_ogle' in v]; Kt=[v for v in K if v['contrast']>=thr]
out['ogle_all']=[sum(v['correct'] for v in K),len(K)]; out['ogle_thr']=[sum(v['correct'] for v in Kt),len(Kt)]
out['ogle_thr_P']=[(round(v['P_ogle'],3),v['correct']) for v in Kt]
harm=lambda a,b:any(abs(a/b/m_-1)<0.01 for m_ in (0.5,1,2))
both=[k for k,v in P0.items() if 'P_ogle' not in v and v['contrast']>=thr and k in P1]
out['agree']=[sum(harm(P0[k]['P_best'],P1[k]['P_best']) for k in both),len(both)]
P6=json.load(open(R+'p3/p1006.json')); C=json.load(open(R+'p3/cat3.json'))['cat']
ebl=[c for c in C if c['new'] and c['clean'] and c['eb_like']]
col=lambda c:P6.get(str(c['id']),{}).get('c87_213')
s=[col(c) for c in ebl if str(c['id']) in P0 and P0[str(c['id'])]['contrast']>=thr and P0[str(c['id'])]['P_best']<0.45 and col(c) is not None]
l=[col(c) for c in ebl if str(c['id']) in P0 and P0[str(c['id'])]['contrast']>=thr and P0[str(c['id'])]['P_best']>=0.45 and col(c) is not None]
out['col_short']=[len(s),float(np.median(s)) if s else np.nan]; out['col_long']=[len(l),float(np.median(l)) if l else np.nan]; out['col_ks']=float(ks_2samp(s,l).pvalue) if s and l else np.nan
out['n_uniq']=sum(1 for c in ebl if str(c['id']) in P0 and P0[str(c['id'])]['contrast']>=thr)
json.dump(out,open(R+'p3/period_cal.json','w'),indent=1,default=float); print(json.dumps(out,default=float))
