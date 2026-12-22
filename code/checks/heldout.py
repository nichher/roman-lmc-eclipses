import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *
from scipy.spatial import cKDTree
from scipy.stats import beta
J=lambda k,n:(round(k/n,3),round(float(beta.ppf(.025,k+.5,n-k+.5)),3),round(float(beta.ppf(.975,k+.5,n-k+.5)),3))
C=json.load(open(R+'p3/cat3.json'))['cat']; rng=np.random.default_rng(3); out={}
ec=[c for c in C if c.get('ocvs_cls')=='ecl' and 'q' in c]; rr=[c for c in C if c.get('ocvs_cls')=='rrlyr' and 'q' in c]
f=lambda L:np.array([[c['q']['A']['skew'],c['flip_ratio'],max(c['q'][e]['noise_ratio'] for e in 'AB'),c['sustained'],] for c in L],float)
e,r=f(ec),f(rr); sk=np.arange(-2,0.26,.125); fr=np.arange(.2,1.55,.1)
g=lambda X,s,q:(X[:,0]<s)&(X[:,1]<q)
def fit(e,r): return max(((g(e,s,q).mean()-g(r,s,q).mean(),-abs(s+.75)-abs(q-.8),s,q) for s in sk for q in fr))[2:]
print('n ecl,rrl',len(e),len(r),'fixed cuts',g(e,-.75,.8).sum(),g(r,-.75,.8).sum(),'best on all',fit(e,r))
res=[]
for _ in range(400):
    a=rng.permutation(len(e)); b=rng.permutation(len(r)); ha,hb=len(e)//2,len(r)//2; s,q=fit(e[a[:ha]],r[b[:hb]]); res.append((g(e[a[:ha]],s,q).mean(),g(e[a[ha:]],s,q).mean(),g(r[b[:hb]],s,q).mean(),g(r[b[hb:]],s,q).mean(),s,q,g(e[a[ha:]],-.75,.8).mean()))
res=np.array(res); out['shape_split']=dict(train_ecl=res[:,0].mean(),test_ecl=res[:,1].mean(),test_ecl_sd=res[:,1].std(),train_rrl=res[:,2].mean(),test_rrl=res[:,3].mean(),s_med=float(np.median(res[:,4])),q_med=float(np.median(res[:,5]))); print('halves refit: ',out['shape_split'])
# independent known eclipsing: external labels among the uncatalogued detections
O=cats(); xy=np.array([[c['ra']*CD,c['dec']] for c in C]); isf={'vishnu':lambda x:x['cls']=='eclipse_candidate','scope':lambda x:x['cls'] in('EA','EB','EW'),'cao_ecl':lambda x:x['sky']=='EB-like','cao_per':lambda x:x['cls'] in('EA','EW'),'bn_faint':lambda x:True,'bn_bright':lambda x:x['cls'] in('eclipse','partial','pair')}
team={'vishnu':0,'scope':1,'cao_ecl':2,'cao_per':2,'bn_faint':3,'bn_bright':3}; L=np.zeros((len(C),4),bool); anyv=np.zeros((len(C),4),bool)
for k in isf:
    T=cKDTree(np.array([[x['ra']*CD,x['dec']] for x in O[k]])); d,j=T.query(xy)
    for i in np.where(d*3600<.3)[0]: L[i,team[k]]|=isf[k](O[k][j[i]]); anyv[i,team[k]]=True
for k in('cao_slow','cao_dipA'):
    T=cKDTree(np.array([[x['ra']*CD,x['dec']] for x in O[k]])); anyv[T.query(xy)[0]*3600<.3,2]=True
n=L.sum(1); nv=anyv.sum(1); new=np.array([c['new'] for c in C]); cl=np.array([c['clean'] for c in C]); eb=np.array([c['eb_like'] for c in C]); su=np.array([bool(c['sustained']) for c in C]); sc=np.array([bool(c.get('scatter')) for c in C])
print('uncatalogued detections by number of teams calling them eclipsing:'); T2={}
for m in range(5):
    q=new&(n==m); T2[m]=dict(n=int(q.sum()),sust=int((q&su).sum()),noband=int((q&su&~sc).sum()),clean=int((q&cl).sum()),cat=int((q&cl&eb).sum())); print(m,T2[m])
out['ext_by_n']=T2
for m in(1,2,3):
    q=new&(n>=m); k=(q&cl&eb).sum(); print(f'>= {m} teams: n={q.sum()} clean {J((q&cl).sum(),q.sum())} in catalogue {J(k,q.sum())}'); out[f'ext_ge{m}']=dict(n=int(q.sum()),clean=int((q&cl).sum()),cat=int(k))
q=new&~cl; print('rejected by cleaning',q.sum(),'of them called eclipsing by >=1/2 teams',(q&(n>=1)).sum(),(q&(n>=2)).sum(),'; listed as any variable',(q&(nv>=1)).sum())
q=new&cl&~eb; print('uncertain class',q.sum(),'eclipsing >=1/2',(q&(n>=1)).sum(),(q&(n>=2)).sum(),'any var',(q&(nv>=1)).sum())
q=new&cl&eb; print('catalogue',q.sum(),'eclipsing >=1/2',(q&(n>=1)).sum(),(q&(n>=2)).sum())
# periods: threshold on one half, tested on the other
P_=json.load(open(R+'p3/periods_inj.json')); p=np.array([[x['contrast'],x['ok'],x['P']] for x in P_],float); G=(0.005,0.01,0.015,0.02,0.025,0.03,0.04,0.05); tr=[];te=[];th=[]; te1=[]
for _ in range(1000):
    a=rng.permutation(len(p)); u,v=p[a[:300]],p[a[300:]]; t=next((x for x in G if (u[:,0]>=x).sum()>=30 and u[u[:,0]>=x,1].mean()>=.9),.03); th.append(t); tr.append(u[u[:,0]>=t,1].mean()); te.append(v[v[:,0]>=t,1].mean())
from collections import Counter
out['period_split']=dict(train=float(np.mean(tr)),test=float(np.mean(te)),test_sd=float(np.std(te)),thr=dict(Counter(map(str,th)))); print('period split',out['period_split'])
for t in(.005,.01,.015): m=p[:,0]>=t; print('thr',t,int(p[m,1].sum()),int(m.sum()))
json.dump(out,open(P+'heldout.json','w'),indent=1,default=float); np.savez(P+'ext_flags.npz',L=L,anyv=anyv,id=[c['id'] for c in C])
