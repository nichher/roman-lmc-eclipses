import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *
from collections import Counter
from scipy.spatial import cKDTree
E=ours(); O=cats(); xy=np.array([[x['ra']*CD,x['dec']] for x in E]); RAD=float(sys.argv[1]) if len(sys.argv)>1 else 0.3
def iseb(k,x):
    c=x['cls']
    return (k=='vishnu' and c=='eclipse_candidate') or (k=='cao_ecl' and x.get('sky')=='EB-like') or (k=='cao_per' and c in('EA','EW')) or k in('bn_faint','singles') or (k=='scope' and c in('EA','EB','EW')) or (k=='bn_bright' and c in('eclipse','partial','pair'))
c0=lambda x:x['cls']
def level(k,x):   # 3 = listed as eclipsing; 2 = listed as variable of another/no type, or an eclipse event; 1 = only in an unvetted or rejected list
    if iseb(k,x): return 3
    if k in('cao_dipA','cao_rej') or (k=='scope' and c0(x) in('blend','ccd artifact')) or (k=='cao_ecl' and str(x.get('sky')).startswith('Artifact')): return 1
    return 2
def match(q):
    out=[{} for _ in q]
    for k,L in O.items():
        T=cKDTree(np.array([[x['ra']*CD,x['dec']] for x in L])); d,j=T.query(q)
        for i in np.where(d*3600<RAD)[0]: out[i][k]=(level(k,L[j[i]]),L[j[i]],d[i]*3600)
    return out
M=match(xy); lv=np.array([max([v[0] for v in m.values()],default=0) for m in M])
gold=np.array([x['gold'] for x in E]); F=np.array([x['F146'] for x in E]); ft=F>=22
def tab(m,s): print(f"{s:28s} n={m.sum():4d} eclipsing={(lv[m]==3).sum():4d} variable/other={(lv[m]==2).sum():3d} unvetted/rejected={(lv[m]==1).sum():3d} NONE={(lv[m]==0).sum():3d}")
print('radius',RAD)
for m,s in ((np.ones(440,bool),'all'),(gold,'gold (all mags)'),(gold&~ft,'gold F<22'),(gold&ft,'gold F>=22'),(~gold&~ft,'standard'),(ft,'faint (all F>=22)'),(~gold&ft,'faint not gold')): tab(m,s)
off=[(d*np.cos(a),d*np.sin(a)) for d in (5,10,20) for a in np.arange(8)*np.pi/4]
cc=np.array([[sum(max([v[0] for v in m.values()],default=0)>=t for m in match(xy+np.array(o)/3600)) for t in(3,1)] for o in off]); print('shifted control (24 offsets): eclipsing mean %.2f max %d; any list mean %.2f max %d'%(cc[:,0].mean(),cc[:,0].max(),cc[:,1].mean(),cc[:,1].max()))
teams={'vishnu597 (11 Dec)':['vishnu'],'scope-ml (12 Dec)':['scope'],'Cao+ (11-13 Dec, incl. skydex ledger)':['cao_ecl','cao_per','cao_dipA','cao_slow','cao_rej'],'BN (16-21 Dec)':['bn_faint','bn_bright','bn_ngc1916','singles']}
for t,ks in teams.items():
    l=np.array([max([m[k][0] for k in ks if k in m],default=0) for m in M]); print(t,'eclipsing',(l==3).sum(),'variable',(l==2).sum(),'unvetted',(l==1).sum(),'any',(l>0).sum())
print('list classes',{k:Counter(m[k][1].get('sky') or m[k][1]['cls'] for m in M if k in m) for k in O})
A=np.array([[max([m[k][0] for k in ks if k in m],default=0) for ks in teams.values()] for m in M]); print('number of teams listing (any level>=2)',Counter((A>=2).sum(1).tolist()),'as eclipsing',Counter((A==3).sum(1).tolist()))
# by date
for lab,ks in (('by 11 Dec: vishnu',['vishnu']),('by 13 Dec: +Cao/skydex+scope-ml',['vishnu','scope','cao_ecl','cao_per','cao_dipA','cao_slow','cao_rej'])):
    l=np.array([max([m[k][0] for k in ks if k in m],default=0) for m in M]); print(lab,'eclipsing',(l==3).sum(),'none',(l==0).sum())
json.dump([dict(id=E[i]['id'],level=int(lv[i]),gold=bool(gold[i]),F146=float(F[i]),m={k:dict(level=v[0],id=str(v[1]['id']),cls=v[1].get('sky') or v[1]['cls'],P=v[1]['P'],sep=v[2]) for k,v in M[i].items()}) for i in range(440)],open(P+f'xmatch_r{RAD}.json','w'))
n=lv==0; print('NONE: med F146 %.2f, SNRA med %.0f vs %.0f; SNRB %.0f vs %.0f; depA %.3f vs %.3f'%(np.median(F[n]),*[np.median([E[i][k] for i in np.where(mm)[0]]) for k in('snrA','snrB','depA') for mm in(n,~n)]))
print('NONE ids',[E[i]['id'] for i in np.where(n)[0]])
