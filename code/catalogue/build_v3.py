"""Catalogue v3: cross-epoch single-event detections from the v3 run (p3/res3/*/o/1018_*/stars.npz + lc_top.npz),
null (flipped), known-variable cross-match (OCVS all classes local, OGLE ECL ephemeris list, Gaia DR4 EB complete list, VSX, Gaia DR3 vclassre),
light-curve quality (sustained dip, isolated-outlier fraction), blend test against neighbours, EB-vs-pulsator shape class.
Output p3/cat3.json (+ p3/lc3/<id>.npz)."""
import os,sys
import glob,json,os,sys,numpy as np
from scipy.spatial import cKDTree
from scipy import ndimage
from scipy.stats import skew
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); THR=float(os.environ.get('THR','15')); cd=np.cos(np.radians(-69.55))
os.makedirs(R+'p3/lc3',exist_ok=True)
rows=[];lcs={}
for f in sorted(glob.glob(R+'p3/res3/*/o/1018_*/stars.npz')):
    det=int(f.split('1018_')[-1].split('/')[0]); z=np.load(f); c=z['cols']; n0=list(z['names'])
    KC=['ra','dec','mag','rms','se_snr','se_t0','se_D','se_dep','se_snr_f','group','i']
    rows.append(np.c_[c[:,[n0.index(k) for k in KC]],np.full(len(c),det)]); lcs[det]=f.replace('stars.npz','lc_top.npz'); del c,z
n=KC; ix={k:i for i,k in enumerate(n)}; ix['det']=len(n)
S=np.vstack(rows); del rows
G={g:S[S[:,ix['group']]==g] for g in (0,1)}; del S; TG={g:cKDTree(np.c_[G[g][:,0]*cd,G[g][:,1]]) for g in (0,1)}
def pairs(col,thr):
    a=G[0][G[0][:,ix[col]]>=thr]; b=G[1]; d,j=TG[1].query(np.c_[a[:,0]*cd,a[:,1]],distance_upper_bound=0.15/3600); m=np.isfinite(d)
    a,bb=a[m],b[j[m]]; k=bb[:,ix[col]]>=thr; return a[k],bb[k]
null={}
for thr in (10,12,15,20,30,50):
    null[thr]=(len(pairs('se_snr',thr)[0]),len(pairs('se_snr_f',thr)[0]))
print('cross-epoch real/flipped',null)
A,B=pairs('se_snr',THR)
# dedup across detector overlaps (0.3"), keep highest SNR
o=np.argsort(-A[:,ix['se_snr']]); A,B=A[o],B[o]; keep=[]; T=None; kept=[]
for i in range(len(A)):
    p=[A[i,0]*cd,A[i,1]]
    if kept and len(cKDTree(kept).query_ball_point(p,0.3/3600)): continue
    kept.append(p); keep.append(i)
A,B=A[keep],B[keep]; N=len(A); print('unique cross-epoch',N)
# ---------- known variables
oc=json.load(open(R+'p3/ocvs_box.json'))
ogt={}
for l in open(R+'dl_ocvs/ogle_ecl_box.tsv').read().split('\n')[3:]:
    p=l.split('\t')
    if len(p)>7 and p[0].strip():
        try:
            h=[float(x) for x in p[1].split()]; d_=[float(x) for x in p[2].split()]
            ra=15*(h[0]+h[1]/60+h[2]/3600); de=-(abs(d_[0])+d_[1]/60+d_[2]/3600)
            ogt[p[0].strip()]=dict(id=p[0].strip(),cls='ecl',ra=ra,dec=de,P=float(p[3]),T0=float(p[4])+2450000)
        except ValueError: pass
for x in oc:
    if x['id'] not in ogt: ogt[x['id']]=x
OC=list(ogt.values()); TO=cKDTree(np.c_[[x['ra']*cd for x in OC],[x['dec'] for x in OC]])
def viz(fn,racol='_RAJ2000',decol='_DEJ2000',name=None):
    L=[l.split('\t') for l in open(fn).read().split('\n') if l and not l.startswith('#')]
    h=[x.strip() for x in L[0]]; out=[]
    for r in L[3:]:
        d=dict(zip(h,[x.strip() for x in r]))
        try: out.append(dict(ra=float(d[racol]),dec=float(d[decol]),name=d.get(name,''),cls=d.get('Type',d.get('Class',''))))
        except (ValueError,KeyError): pass
    return out
VSX=viz(R+'dl_viz/B_vsx_vsx.tsv',name='Name'); GD3=viz(R+'dl_viz/I_358_vclassre.tsv',name='Source')
ERO=viz(R+'referee_work/dl/eros_vizier.cfa.harvard.edu.tsv',name='EROS-ID'); MAC=viz(R+'referee_work/dl/macho.tsv',name='Seqn')
TER=cKDTree(np.c_[[x['ra']*cd for x in ERO],[x['dec'] for x in ERO]]); TMA=cKDTree(np.c_[[x['ra']*cd for x in MAC],[x['dec'] for x in MAC]])
TV=cKDTree(np.c_[[x['ra']*cd for x in VSX],[x['dec'] for x in VSX]]); T3=cKDTree(np.c_[[x['ra']*cd for x in GD3],[x['dec'] for x in GD3]])
GE=json.load(open(R+'p3/gaia/gaia_eb_list.json')); TE=cKDTree(np.c_[[x['ra']*cd for x in GE],[x['dec'] for x in GE]])
def xm(ra,de):
    p=[ra*cd,de]; r={}
    d,j=TO.query(p)
    if d*3600<1.0: r['ocvs']=OC[j]['id']; r['ocvs_cls']=OC[j]['cls']; r['ocvs_sep']=d*3600
    for nm,T_,L_,rad in (('vsx',TV,VSX,float(os.environ.get('VSXR','1.0'))),('gaia_dr3',T3,GD3,1.0),('gaia_dr4_eb',TE,GE,1.0),('eros2',TER,ERO,1.0),('macho',TMA,MAC,1.5)):
        d,j=T_.query(p)
        if d*3600<rad: r[nm]=L_[j].get('name') or L_[j].get('source_id'); r[nm+'_cls']=L_[j].get('cls')
    return r
X=[xm(a[0],a[1]) for a in A]; Xo=[xm(a[0]+20/3600/cd,a[1]) for a in A]
cnt=lambda XX:{k:sum(1 for x in XX if k in x) for k in ('ocvs','vsx','gaia_dr3','gaia_dr4_eb','eros2','macho')}|{'any':sum(1 for x in XX if x)}
print('xmatch real',cnt(X),'offset',cnt(Xo))
# ---------- light curves, quality
ZC={}
def getlc(a,b):
    out=[]
    for row,pre in ((a,'4017_-3478_'),(b,'4019_-3478_')):
        det=int(row[ix['det']])
        if det not in ZC: ZC[det]=np.load(lcs[det])
        z=ZC[det]; k=pre+str(int(row[ix['i']]))
        if k in z.files:
            l=z[k]; l=l[np.isfinite(l[:,1])]; out.append(l)
    return out
def quality(t,f):
    o=np.argsort(t); t,f=t[o],f[o]; sm=ndimage.median_filter(f,5,mode='nearest'); base=np.percentile(sm,80); sig=1.4826*np.median(np.abs(np.diff(f)))/np.sqrt(2)
    dep_s=base-sm.min(); dep_r=base-np.percentile(f,0.5)
    low=f<base-max(5*sig,0.5*dep_r); nb=np.r_[False,low[:-1]]|np.r_[low[1:],False]
    q_=np.percentile(f,[80,95]); nr=float(sig/max((q_[1]-q_[0])/0.8035,1e-6))  # p2p/upper-tail noise: >>1 for interleaved confusion bands
    return dict(noise_ratio=nr,dep_s=float(dep_s),dep_r=float(dep_r),sig=float(sig),ok=bool(dep_s>max(4*sig/np.sqrt(5)*1.25,0.5*dep_r)),n_low=int(low.sum()),n_iso=int((low&~nb).sum()),
                skew=float(skew(f)),edge_min=bool(min(t[np.argmin(sm)]-t[0],t[-1]-t[np.argmin(sm)])<0.01))
cat=[]
for i in range(N):
    a,b=A[i],B[i]; L=getlc(a,b)
    c=dict(id=i,ra=float(a[0]),dec=float(a[1]),F146=float(a[ix['mag']]),det=int(a[ix['det']]),detB=int(b[ix['det']]),snrA=float(a[ix['se_snr']]),snrB=float(b[ix['se_snr']]),
           depA=float(a[ix['se_dep']]),depB=float(b[ix['se_dep']]),tA=float(a[ix['se_t0']]),tB=float(b[ix['se_t0']]),DA=float(a[ix['se_D']]),
           fsnrA=float(a[ix['se_snr_f']]),fsnrB=float(b[ix['se_snr_f']]),rmsA=float(a[ix['rms']]),**X[i])
    if len(L)==2:
        q={ep:quality(l[:,0].astype(float),l[:,1].astype(float)) for ep,l in zip('AB',L)}
        c['q']=q; c['sustained']=q['A']['ok'] and q['B']['ok']
        qm=max(q.values(),key=lambda v:v['n_low']); c['scatter']=bool(qm['n_low']>=10 and qm['n_iso']>0.5*qm['n_low']) or max(v['noise_ratio'] for v in q.values())>1.8  # OGLE ECL max 1.67  # bimodal catalogue-confusion band
        np.savez_compressed(R+f'p3/lc3/{i}.npz',t=np.r_[L[0][:,0],L[1][:,0]].astype(float),f=np.r_[L[0][:,1],L[1][:,1]].astype(float),dx=np.r_[L[0][:,2],L[1][:,2]],dy=np.r_[L[0][:,3],L[1][:,3]])
    else: c['sustained']=None
    # blend: a neighbour (<3") dipping at the same time in both epochs with a larger flux deficit
    fl=10**(-0.4*(c['F146']-25)); bl=[]
    for g,row,t0 in ((0,a,c['tA']),(1,b,c['tB'])):
        jj=TG[g].query_ball_point([row[0]*cd,row[1]],3/3600)
        for j in jj:
            nb=G[g][j]
            if abs(nb[0]-row[0])<1e-9 and abs(nb[1]-row[1])<1e-9: continue
            if nb[ix['se_snr']]>=8 and abs(nb[ix['se_t0']]-t0)<0.05:
                bl.append((g,float(np.hypot((nb[0]-row[0])*cd,nb[1]-row[1])*3600),float(nb[ix['mag']]),float(nb[ix['se_dep']]*10**(-0.4*(nb[ix['mag']]-25))/(row[ix['se_dep']]*fl+1e-12))))
    c['nbr_dips']=bl
    c['blend_reject']=any(x[0]==0 and x[3]>1 for x in bl) and any(x[0]==1 and x[3]>1 for x in bl)
    cat.append(c)
for c in cat:
    c['known']=any(k in c for k in ('ocvs','vsx','gaia_dr3','gaia_dr4_eb','eros2','macho')); c['new']=not c['known']
    c['clean']=bool(c.get('sustained') and not c['blend_reject'] and not c.get('scatter'))
    fr=max(c['fsnrA'],c['fsnrB'])/max(min(c['snrA'],c['snrB']),1e-9); c['flip_ratio']=fr
    c['eb_like']=bool('q' in c and c['q']['A']['skew']<-0.75 and fr<0.8)  # calibrated on OCVS ECL (77% kept) vs RRLYR (17% kept)
json.dump(dict(null={str(k):v for k,v in null.items()},n_unique=N,xm_real=cnt(X),xm_off=cnt(Xo),cat=cat),open(R+'p3/cat3.json','w'),default=float)
known=[c for c in cat if c['known']]
new=[c for c in cat if c not in known]
print('known',len(known),'by OCVS class',{k:sum(1 for c in known if c.get('ocvs_cls')==k) for k in ('ecl','rrlyr','dsct','cep','t2cep','acep','lpv')})
nc=[c for c in new if c['sustained'] and not c['blend_reject'] and not c['scatter']]
print('new clean EB-like',sum(c['eb_like'] for c in nc),'| known ECL EB-like',sum(c['eb_like'] for c in known if c.get('ocvs_cls')=='ecl'),'of',sum(1 for c in known if c.get('ocvs_cls')=='ecl'))
print('new',len(new),'no LC',sum(c['sustained'] is None for c in new),'not sustained',sum(c['sustained'] is False for c in new),'blend',sum(c['blend_reject'] for c in new),'clean',len(nc),'(scatter-flagged',sum(c['scatter'] for c in nc),')')
