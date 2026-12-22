"""Step 3: recovery of OGLE-IV LMC eclipsing binaries in the 1018 footprint.
Inputs: p2/res/*/o/1018_*/stars.npz (every light curve, both epochs: se_snr, se_t0, ...), dl_ocvs/ogle_ecl_box.tsv (P, T0 HJD-2450000),
epoch windows from lc_top.npz. Output p3/ogle_recov.json."""
import os,sys
import glob,json,os,numpy as np
from scipy.spatial import cKDTree
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); RES=os.environ.get('RES','p2/res'); SUF=os.environ.get('SUF','')
S=[];
for f in sorted(glob.glob(R+RES+'/*/o/1018_*/stars.npz')):
    z=np.load(f); c=z['cols']; n=list(z['names']); det=int(f.split('1018_')[-1].split('/')[0])
    S.append(np.c_[c,np.full(len(c),det)])
S=np.vstack(S); col={k:i for i,k in enumerate(n)}; col['det']=len(n)
cd=np.cos(np.radians(-69.55))
G={}
for g in (0,1):
    s=S[S[:,col['group']]==g]; G[g]=dict(a=s,T=cKDTree(np.c_[s[:,0]*cd,s[:,1]]))
# epoch windows (good frames)
z=np.load(glob.glob(R+RES+'/*/o/1018_*/lc_top.npz')[0])
tw={0:z[[k for k in z.files if k.startswith('4017')][0]][:,0].astype(float)+2461000,1:z[[k for k in z.files if k.startswith('4019')][0]][:,0].astype(float)+2461000}
def hms(s,sign=False):
    a=[float(x) for x in s.split()]; v=abs(a[0])+a[1]/60+a[2]/3600
    return (-v if s.strip().startswith('-') else v)
O=[]
for l in open(R+'dl_ocvs/ogle_ecl_box.tsv').read().split('\n')[3:]:
    p=l.split('\t')
    if len(p)<8 or not p[0].strip(): continue
    try: P=float(p[3]); T0=float(p[4])+2450000
    except ValueError: continue
    dep=float(p[5]) if p[5].strip() else np.nan; dep2=float(p[6]) if p[6].strip() else np.nan
    O.append(dict(id=p[0].strip(),ra=hms(p[1])*15,dec=hms(p[2]),P=P,T0=T0,dI=dep,dI2=dep2,type=p[7].strip()))
print('OGLE in box',len(O))
out=[]
for o in O:
    x=[o['ra']*cd,o['dec']]; r={}
    for g in (0,1):
        a=G[g]['a']; T=G[g]['T']
        nfp=len(T.query_ball_point(x,3/3600))
        j=T.query_ball_point(x,0.4/3600)
        if j:
            j=np.array(j); jb=j[np.argmin(a[j,col['mag']])]  # brightest Roman star within 0.4"
            sep=np.hypot((a[jb,0]-o['ra'])*cd,a[jb,1]-o['dec'])*3600
            r[g]=dict(nfp=nfp,mag=float(a[jb,col['mag']]),rms=float(a[jb,col['rms']]),snr=float(a[jb,col['se_snr']]),t=float(a[jb,col['se_t0']]),
                      dep=float(a[jb,col['se_dep']]),D=float(a[jb,col['se_D']]),sep=float(sep),det=int(a[jb,col['det']]),nwithin=len(j))
        else: r[g]=dict(nfp=nfp)
        # predicted eclipses inside the window: count good frames within +-0.5 h of a predicted primary / secondary centre
        t=tw[g]; ph=((t-o['T0'])/o['P'])%1
        dph=np.minimum(ph,1-ph)*o['P']; dps=np.abs(ph-0.5)*o['P']
        r[g]['n_prim']=int((dph<0.5/24).sum()); r[g]['n_sec']=int((dps<0.5/24).sum())
        # nearest predicted primary/secondary to the detected dip time
        if 't' in r[g] and r[g]['snr']>0:
            e=(r[g]['t']-o['T0'])/o['P']; r[g]['dt_prim']=float((e-np.round(e))*o['P']); r[g]['dt_sec']=float((e-0.5-np.round(e-0.5))*o['P'])
    o['g']=r; out.append(o)
json.dump(out,open(R+f'p3/ogle_recov{SUF}.json','w'))
infp=[o for o in out if o['g'][0]['nfp']>=5 and o['g'][1]['nfp']>=5]
print('in footprint both epochs',len(infp),' g0 only',sum(1 for o in out if o['g'][0]['nfp']>=5),' g1',sum(1 for o in out if o['g'][1]['nfp']>=5))
