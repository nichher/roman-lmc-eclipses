import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from grade import *; import os
S=[json.loads(l) for l in open(P+'img_ext/meta.jsonl')]; PS,_=epsf([P+f"img_ext/{m['k']}.npz" for m in S if m['mag']<21.3 and not m.get('sat') and os.path.exists(P+f"img_ext/{m['k']}.npz")],('A_out',)); r=[]
for m in S:
    f=P+f"img_ext/{m['k']}.npz"
    if not os.path.exists(f): continue
    z=np.load(f); o,o2=z['A_out'],z['A_out2']; fd=1-np.median(m['flux_in'])/np.median(m['flux_out'][:5]); m2=rr<=2; amp=np.linalg.lstsq(np.c_[PS[m2],np.ones(m2.sum())],np.nan_to_num(o[m2]),rcond=None)[0][0]
    d=max(m['dep'],0); g=grade(z['A_in_'],o); n=grade(o2,o); i=grade(o2-d*amp*PS,o); r.append(dict(k=m['k'],stratum=m['stratum'],mag=m['mag'],snr=m['snr'],dep=d,catdip=fd,real=g['ok'],null=n['ok'],inj=i['ok'],off=g['off'],corr=g['corr'],sn=g['sn']))
json.dump(r,open(P+'grades_ext.json','w'),default=float); print(len(r))
for s in ('scope only','cao only','bn only','vishnu only','two','three or four'):
    q=[x for x in r if x['stratum']==s]; n=len(q); print(f"{s:14s} image-confirmed {Jf(sum(x['real'] for x in q),n)} no-dip FP {Jf(sum(x['null'] for x in q),n)} recall injected {Jf(sum(x['inj'] for x in q),n)} med depth {np.median([x['dep'] for x in q]):.3f} SNR>=15: {Jf(sum(x['real'] for x in q if x['snr']>=15),sum(x['snr']>=15 for x in q))}; among recallable {Jf(sum(x['real'] for x in q if x['inj']),sum(x['inj'] for x in q))}")
