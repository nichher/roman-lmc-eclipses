import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from grade import *
G={int(k):v for k,v in json.load(open(P+'grades.json')).items()}; C={c['id']:c for c in json.load(open(R+'p3/cat3.json'))['cat']}; r50=json.load(open(R+'p3/rand50_ids.json')); X16=[x['id'] for x in json.load(open(P+'xmatch_r0.3.json')) if x['level']==0]; O={x['id'] for x in ours()}
L=np.load(P+'ext_flags.npz'); nx=dict(zip(L['id'].tolist(),L['L'].sum(1).tolist())); ok=lambda k,e,w:bool((G[k][e].get(w) or {}).get('ok'))
def S(ids):
    ids=[k for k in ids if k in G]; n=len(ids); q={}
    for w in('real','inj','null'):
        a=np.array([ok(k,'A',w) for k in ids],bool); b=np.array([ok(k,'B',w) for k in ids],bool); q[w]=dict(A=int(a.sum()),B=int(b.sum()),any=int((a|b).sum()),both=int((a&b).sum()))
    t=[k for k in ids if ok(k,'A','inj') and ok(k,'B','inj')]; q['testable']=len(t); q['testable_both']=sum(ok(k,'A','real') and ok(k,'B','real') for k in t); q['testable_any']=sum(ok(k,'A','real') or ok(k,'B','real') for k in t); q['n']=n; return q
al=[k for k in G if k in O and (k in r50 or k not in X16)]; sets={'rand50':r50,'rand':al,'rand_bright':[k for k in al if C[k]['F146']<22],'rand_faint':[k for k in al if C[k]['F146']>=22],'rand_gold':[k for k in al if C[k]['gold']],'rand_notgold':[k for k in al if not C[k]['gold']],'unlisted16':X16,'ogle':[k for k in G if C[k].get('ocvs_cls')=='ecl']}
for a,b in((0,1),(2,2),(3,4)): sets[f'ext{a}{b}']=[k for k in al if a<=nx[k]<=b]
out={k:S(v) for k,v in sets.items()}
for k,v in out.items(): print(k,v)
json.dump(out,open(P+'img_summary.json','w'),indent=1)
