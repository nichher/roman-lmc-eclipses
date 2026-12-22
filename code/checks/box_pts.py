"""Finite points inside the detection box of every one of the 440, both windows; leverage of a <3-point box."""
import os,sys
import json,glob,numpy as np
from scipy.spatial import cKDTree
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); C=json.load(open(R+'p3/cat3.json'))['cat']; E=[c for c in C if c['new'] and c['clean'] and c['eb_like']]; cd=np.cos(np.radians(-69.55))
B=[]
for f in glob.glob(R+'p3/res3/*/o/1018_*/stars.npz'):
    z=np.load(f); n=list(z['names']); c=z['cols'][:,[n.index(k) for k in('ra','dec','se_snr','se_t0','se_D','group')]]; B.append(c[(c[:,2]>=14.9)])
B=np.vstack(B); out={}
for ep,g,kt in(('A',0,'tA'),('B',1,'tB')):
    b=B[B[:,5]==g]; T=cKDTree(np.c_[b[:,0]*cd,b[:,1]]); r=[]
    for c in E:
        k=[j for j in T.query_ball_point([c['ra']*cd,c['dec']],0.16/3600) if abs(b[j,3]-c[kt])<1e-6]; D=b[k[0],4]; z=np.load(R+f"p3/lc3/{c['id']}.npz"); t=z['t'][np.isfinite(z['f'])]+2461000
        r.append((int((np.abs(t-c[kt])<=D/2+7e-4).sum()),D*24))
    r=np.array(r); out[ep]=dict(min=int(r[:,0].min()),p1=float(np.percentile(r[:,0],1)),p5=float(np.percentile(r[:,0],5)),med=float(np.median(r[:,0])),lt10=int((r[:,0]<10).sum()),D_counts={str(d):int((np.abs(r[:,1]-d)<.01).sum()) for d in(.5,1,2)}); print(ep,out[ep],'ids lt10',[E[i]['id'] for i in np.where(r[:,0]<10)[0]][:10])
json.dump(out,open(R+'p4/box_pts.json','w'))
