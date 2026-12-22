import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *
from scipy.spatial import cKDTree
import itertools
O=cats(); RAD=0.3/3600
isf={'vishnu':('vishnu',lambda x:x['cls']=='eclipse_candidate'),'scope':('scope',lambda x:x['cls'] in('EA','EB','EW')),'cao_ecl':('cao',lambda x:x['sky']=='EB-like'),'cao_per':('cao',lambda x:x['cls'] in('EA','EW')),'bn_faint':('bn',lambda x:True),'bn_bright':('bn',lambda x:x['cls'] in('eclipse','partial','pair'))}
LN=['vishnu','scope','cao','bn','ours']; S={k:[] for k in LN}
for k,(t,f) in isf.items(): S[t]+=[(x['ra']*CD,x['dec'],x['mag']) for x in O[k] if f(x)]
C=json.load(open(R+'p3/cat3.json'))['cat']
S['ours']=[(c['ra']*CD,c['dec'],c['F146']) for c in C if c['clean'] and c['eb_like']]      # incl. known variables, like the others
S={k:np.array(v,float) for k,v in S.items()}
A=np.vstack([np.c_[v,np.full(len(v),i)] for i,(k,v) in enumerate(S.items())]); T=cKDTree(A[:,:2])
par=np.arange(len(A))
def fd(i):
    while par[i]!=i: par[i]=par[par[i]]; i=par[i]
    return i
for a,b in T.query_pairs(RAD): par[fd(a)]=fd(b)
r=np.array([fd(i) for i in range(len(A))]); u,inv=np.unique(r,return_inverse=True); M=np.zeros((len(u),5),bool); M[inv,A[:,3].astype(int)]=True
xy=np.array([np.zeros(2)]*len(u)); cnt=np.bincount(inv); xy=np.c_[np.bincount(inv,A[:,0])/cnt,np.bincount(inv,A[:,1])/cnt]; mag=np.array([np.nanmedian(A[inv==i,2]) for i in range(len(u))])
out={'n':{k:int(M[:,i].sum()) for i,k in enumerate(LN)},'union':len(u),'support':{int(s):int((M.sum(1)==s).sum()) for s in range(1,6)}}
print('systems per list',out['n'],'union',len(u),'support',out['support'])
kn=[]
for l in ('ocvs',):
    import csv as _c
oc=json.load(open(R+'p3/ocvs_box.json')); To=cKDTree(np.array([[x['ra']*CD,x['dec']] for x in oc])); isog=To.query(xy)[0]*3600<1.0; print('in OCVS',isog.sum(),{int(s):(int((isog&(M.sum(1)==s)).sum())) for s in range(1,6)})
print('pair table for 21<=F<22.5 not in OCVS: rows = list, columns = fraction of the row list also in column')
q=(mag>=21)&(mag<22.5)&~isog; tab={}
for i,a in enumerate(LN):
    n=(q&M[:,i]).sum(); tab[a]={b:float((q&M[:,i]&M[:,j]).sum()/n) for j,b in enumerate(LN)}; tab[a]['n']=int(n); print(f"{a:7s} n={n:5d} "+' '.join(f"{b}:{tab[a][b]:.2f}" for b in LN))
out['pair_21_22.5_notOCVS']=tab
for lo,hi in((16,20),(20,21),(21,22),(22,23.5)):
    m=(mag>=lo)&(mag<hi); print(lo,hi,'union',m.sum(),'>=2',(m&(M.sum(1)>=2)).sum(),'>=3',(m&(M.sum(1)>=3)).sum(),{k:int((m&M[:,i]).sum()) for i,k in enumerate(LN)})
# known OGLE eclipsing binaries: recall of each list on a common denominator (light curves in both our windows)
rec=json.load(open(R+'p3/ogle_recov_v3.json')); rec=rec if isinstance(rec,list) else rec.get('rows',rec); print(type(rec),len(rec),str(rec[0])[:400])
json.dump(out,open(P+'overlap.json','w'),indent=1); np.savez(P+'union.npz',M=M,xy=xy,mag=mag,ocvs=isog,names=LN)
