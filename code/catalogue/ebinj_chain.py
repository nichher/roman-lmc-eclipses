"""Full-cut-chain completeness from the injected light curves (run 50630575754, TS_EBLC=1; same seeds as run 50615679524).
Chain = catalogue chain: SNR>=15 both epochs + dip on an injected eclipse in both, sustained dip (both epochs), no confusion band
(n_low/iso or p2p/upper-tail noise ratio>1.8), EB-like shape (epoch-A skew<-0.75, flipped/real SNR<0.8). The blend test needs
neighbours and is not applied (it removes no star the other cuts keep, sec. 3). Gold = also non-edge minima in both epochs."""
import os,sys
import glob,json,numpy as np
from scipy import ndimage
from scipy.stats import skew
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')
def quality(t,f):
    o=np.argsort(t); t,f=t[o],f[o]; sm=ndimage.median_filter(f,5,mode='nearest'); base=np.percentile(sm,80); sig=1.4826*np.median(np.abs(np.diff(f)))/np.sqrt(2)
    dep_s=base-sm.min(); dep_r=base-np.percentile(f,0.5)
    low=f<base-max(5*sig,0.5*dep_r); nb=np.r_[False,low[:-1]]|np.r_[low[1:],False]
    q_=np.percentile(f,[80,95]); nr=float(sig/max((q_[1]-q_[0])/0.8035,1e-6))
    return dict(noise_ratio=nr,ok=bool(dep_s>max(4*sig/np.sqrt(5)*1.25,0.5*dep_r)),n_low=int(low.sum()),n_iso=int((low&~nb).sum()),skew=float(skew(f)),
                edge_min=bool(min(t[np.argmin(sm)]-t[0],t[-1]-t[np.argmin(sm)])<0.01))
rows=[]
for f in sorted(glob.glob(R+'p3/res4/*/o/1018_*/ebinj.json')):
    d=json.load(open(f)); r0,r1=d['res']['0'],d['res'].get('1'); z0=np.load(f.replace('ebinj.json','ebinj_lc.npz')); z={k:z0[k] for k in z0.files}
    if r1 is None: continue
    for k in range(len(d['P'])):
        ok=r0['ok'][k] and r1['ok'][k]
        row=dict(sec=d['sec'][k],P=d['P'][k],D=d['D'][k],dep=d['dep'][k],mag=r0['mag'][k],ok=ok,s0=r0['se_snr'][k],s1=r1['se_snr'][k],h0=r0['hit'][k],h1=r1['hit'][k],n0=r0['n_in'][k],n1=r1['n_in'][k],
                 f0=float(z['fsnr0'][k]),f1=float(z['fsnr1'][k]),det=f)
        row['det_ok']=bool(ok and row['s0']>=15 and row['s1']>=15 and row['h0'] and row['h1'])
        if row['det_ok']:
            q={}
            for g,ep in ((0,'A'),(1,'B')):
                l=z[f'lc{g}'][k]; t=z[f't{g}']; m=np.isfinite(l); q[ep]=quality(t[m],l[m].astype(float))
            row['sust']=q['A']['ok'] and q['B']['ok']; qm=max(q.values(),key=lambda v:v['n_low'])
            row['band']=bool(qm['n_low']>=10 and qm['n_iso']>0.5*qm['n_low']) or max(v['noise_ratio'] for v in q.values())>1.8
            fr=max(row['f0'],row['f1'])/max(min(row['s0'],row['s1']),1e-9)
            row['skewA']=q['A']['skew']; row['fr']=fr; row['ebl']=bool(q['A']['skew']<-0.75 and fr<0.8); row['gold']=not q['A']['edge_min'] and not q['B']['edge_min']
        rows.append(row)
X={k:np.array([r.get(k,False) for r in rows]) for k in ('P','D','dep','mag','ok','n0','n1','det_ok','sust','band','ebl','gold')}
X['sec']=np.array([r['sec'] for r in rows]); X['skewA']=np.array([r.get('skewA',np.nan) for r in rows]); X['fr']=np.array([r.get('fr',np.nan) for r in rows])
need=np.maximum(10,0.5*X['D']*1440/1.95); cov=X['ok']&(X['n0']>=need)&(X['n1']>=need)
st={'detected':X['det_ok'],'+sustained':X['det_ok']&X['sust'],'+no band':X['det_ok']&X['sust']&~X['band'],'+EB-like (catalogue)':X['det_ok']&X['sust']&~X['band']&X['ebl']}
st['gold']=st['+EB-like (catalogue)']&X['gold']
NM={'detected':'st_detected','+sustained':'st_sustained','+no band':'st_noband','+EB-like (catalogue)':'st_catalogue','gold':'st_gold'}
np.savez_compressed(R+'p3/ebinj_chain.npz',cov=cov,**X,**{NM[k]:v for k,v in st.items()})
out=dict(n=len(rows),n_cov=int(cov.sum()))
deep=cov&(X['dep']>=0.1)
out['stages_deep_cov']={k:float(v[deep].mean()) for k,v in st.items()}
out['stages_all_cov']={k:float(v[cov].mean()) for k,v in st.items()}
cat=st['+EB-like (catalogue)']
def grid(xk,xe,yk,ye,mask,v=cat):
    return dict(x=xk,xe=xe,y=yk,ye=ye,cells=[[[float(v[m].mean()) if (m:=mask&(X[xk]>=a)&(X[xk]<b)&(X[yk]>=c)&(X[yk]<d)).sum()>=8 else None,int(m.sum())] for c,d in zip(ye[:-1],ye[1:])] for a,b in zip(xe[:-1],xe[1:])])
X['Dh']=X['D']*24
out['mag_dep']=grid('mag',[16,18,19,20,21,21.5,22,22.5,23],'dep',[0.003,0.01,0.03,0.1,0.2,0.4,0.61],cov)
out['mag_dur']=grid('mag',[16,18,20,21,22,23],'Dh',[1,2,3,5,8.1],cov&(X['dep']>=0.1))
out['P']=[dict(P=[a,b],covered=float(cov[m].mean()),catalogue=float(cat[m].mean()),gold=float(st['gold'][m].mean()),cat_given_cov=float(cat[m&cov].mean()) if (m&cov).sum() else None)
          for a,b in ((0.25,0.5),(0.5,1),(1,2),(2,5),(5,10),(10,30)) for m in [(X['P']>=a)&(X['P']<b)&(X['dep']>=0.1)&(X['mag']<21.5)&X['ok']]]
json.dump(out,open(R+'p3/ebinj_chain_summary.json','w'),indent=1)
print(json.dumps({k:out[k] for k in ('n','n_cov','stages_deep_cov','stages_all_cov','P')},indent=0))
