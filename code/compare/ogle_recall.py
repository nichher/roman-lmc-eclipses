"""Recall of each public list on one common truth set: OGLE-IV eclipsing binaries with light curves in both windows (matched Roman star), by F146 and period. BN excluded OGLE stars by design."""
import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *; from scipy.spatial import cKDTree; from scipy.stats import beta
rec=json.load(open(R+'p3/ogle_recov_v3.json')); K=[r for r in rec if all(r['g'][g].get('nfp',0)>=5 for g in '01')]; print('footprint both',len(K),{k:type(v).__name__ for k,v in K[0].items()},json.dumps(K[0]['g']['0'])[:300])
K=[r for r in K if all('mag' in r['g'][g] and r['g'][g]['snr']>0 for g in '01')]; print('with LC',len(K))
O=cats(); T={k:(cKDTree(np.array([[x['ra']*CD,x['dec']] for x in L])),L) for k,L in O.items()}
C=json.load(open(R+'p3/cat3.json'))['cat']; TC=cKDTree(np.array([[c['ra']*CD,c['dec']] for c in C]))
isf={'vishnu':lambda x:x['cls']=='eclipse_candidate','scope':lambda x:x['cls'] in('EA','EB','EW'),'cao_ecl':lambda x:x['sky']=='EB-like','cao_per':lambda x:x['cls'] in('EA','EW')}
X=np.array([[r['ra']*CD,r['dec']] for r in K]); g=lambda k,r=1.0:[(T[k][1][j] if d*3600<r else None) for d,j in zip(*T[k][0].query(X))]
e={k:np.array([x is not None and isf[k](x) for x in g(k)]) for k in isf}; a={k:np.array([x is not None for x in g(k)]) for k in ('vishnu','scope','cao_ecl','cao_per','cao_slow','cao_dipA')}
d,j=TC.query(X); det=d*3600<1; cat=np.array([det[i] and C[j[i]]['clean'] and C[j[i]]['eb_like'] for i in range(len(K))])
Rr={'vishnu597 eclipsing':e['vishnu'],'vishnu597 any':a['vishnu'],'scope-ml eclipsing':e['scope'],'Cao+/skydex eclipsing':e['cao_ecl']|e['cao_per'],'Cao+ any':a['cao_ecl']|a['cao_per']|a['cao_slow']|a['cao_dipA'],'ours two-window detection':det,'ours EB-like':cat}
Pd=np.array([r['P'] for r in K]); out={}
bins=[(0,1),(1,2),(2,4),(4,1e4)]
print(f"{'list':28s} all  "+' '.join(f'P{a}-{b}' for a,b in bins),[int(((Pd>=a)&(Pd<b)).sum()) for a,b in bins])
for k,v in Rr.items():
    out[k]=dict(k=int(v.sum()),n=len(K),byP=[[int(v[(Pd>=a)&(Pd<b)].sum()),int(((Pd>=a)&(Pd<b)).sum())] for a,b in bins]); n=len(K); print(f"{k:28s} {v.sum()}/{n} {v.mean():.2f} ",out[k]['byP'])
json.dump(out,open(P+'ogle_recall.json','w'),indent=1)
