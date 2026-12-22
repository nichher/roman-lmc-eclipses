import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *
X=json.load(open(P+'xmatch_r0.3.json')); S=json.load(open(R+'p3/periods3_no1006.json'))['stars']; THR=0.01
our={int(k):v['P_best'] for k,v in S.items() if 'P_ogle' not in v and v['contrast']>=THR}
rng=np.random.default_rng(1); H=(0.5,1,2)
def rat(a,b,tol): return next((h for h in H if abs(a/b/h-1)<tol),None)
print('ours with period',sum(x['id'] in our for x in X)); out={}
anyok={}; 
for k in('vishnu','scope','cao_per','bn_faint','bn_bright','ALL'):
    pr=[]
    for x in X:
        if x['id'] not in our: continue
        if k!='ALL' and k in x['m'] and x['m'][k]['P']==x['m'][k]['P'] and x['m'][k]['P']: pr.append((our[x['id']],x['m'][k]['P'],x['id']))
    if k=='ALL': break
    for tol in(0.01,0.05):
        r=[rat(a,b,tol) for a,b,_ in pr]; b=np.array([p[1] for p in pr]); sh=np.mean([[rat(a,c,tol) is not None for (a,_,_),c in zip(pr,rng.permutation(b))] for _ in range(200)]) if pr else 0
        out[f'{k}_{tol}']=dict(n=len(pr),same=r.count(1),half=r.count(.5),double=r.count(2),fam=sum(v is not None for v in r),chance=float(sh)); print(k,tol,out[f'{k}_{tol}'])
    for a,b,i in pr: anyok.setdefault(i,[]).append((k,rat(a,b,0.05) is not None,a,b))
n=len(anyok); print('our 167: any external period',n,'agree with >=1 (5%)',sum(any(v[1] for v in q) for q in anyok.values()),'all disagree',sum(not any(v[1] for v in q) for q in anyok.values()))
for lo,hi in((.0,.45),(.45,1),(1,2),(2,99)):
    q=[v for i,v in anyok.items() if lo<=our[i]<hi]; print(lo,hi,'with ext',len(q),'agree>=1',sum(any(z[1] for z in v) for v in q),'ours total',sum(lo<=our.get(x['id'],-1)<hi for x in X))
print('ours without period but external has one',sum(x['id'] not in our and any(v['P']==v['P'] and v['P'] for v in x['m'].values()) for x in X))
# mutual agreement of the external lists on our stars
import itertools
for a,b in itertools.combinations(('vishnu','scope','cao_per','bn_faint'),2):
    q=[(x['m'][a]['P'],x['m'][b]['P']) for x in X if a in x['m'] and b in x['m'] and x['m'][a]['P']==x['m'][a]['P'] and x['m'][b]['P']==x['m'][b]['P'] and x['m'][a]['P'] and x['m'][b]['P']]; print(a,b,'n',len(q),'family 5%',sum(rat(u,v,.05) is not None for u,v in q))
json.dump(out,open(P+'periods_cmp.json','w'),indent=1)
