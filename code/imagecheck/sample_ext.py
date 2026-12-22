"""Stratified random sample of the union of the four external lists (non-OCVS, 20<=F146<23), with the best window-A dip time of our own scan (stars.npz)."""
import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *; from scipy.spatial import cKDTree
U=np.load(P+'union.npz'); M=U['M'][:,:4]; xy=U['xy']; mag=U['mag']; s=M.sum(1); ok=(~U['ocvs'])&(mag>=20)&(mag<23)&(s>=1); rows=[]
for f in sorted(glob.glob(R+'p3/res3/*/o/1018_*/stars.npz')):
    det=int(f.split('1018_')[-1].split('/')[0]); z=np.load(f); n=list(z['names']); c=z['cols'][:,[n.index(k) for k in('ra','dec','mag','se_snr','se_t0','se_D','se_dep','group')]]; c=c[c[:,7]==0]
    T=cKDTree(np.c_[c[:,0]*CD,c[:,1]]); d,j=T.query(xy); m=d*3600<.3
    for i in np.where(m)[0]: rows.append((i,det,d[i]*3600,*c[j[i]]))
A=np.array(rows); best={}
for r in A:
    i=int(r[0])
    if i not in best or r[6]>best[i][6]: best[i]=r
print('union ext',ok.sum(),'with our window-A scan',sum(i in best for i in np.where(ok)[0]))
W=np.array([best[i][6] if i in best else np.nan for i in range(len(s))]); np.savez(P+'union_scan.npz',snrA=W,dep=np.array([best[i][9] if i in best else np.nan for i in range(len(s))]))
st={'scope only':(s==1)&M[:,1],'cao only':(s==1)&M[:,2],'bn only':(s==1)&M[:,3],'vishnu only':(s==1)&M[:,0],'two':s==2,'three or four':s>=3}; N={'scope only':25,'cao only':25,'bn only':15,'vishnu only':10,'two':25,'three or four':25}; rng=np.random.default_rng(20261223); out=[]
for k,m in st.items():
    c=[i for i in np.where(m&ok)[0] if i in best]; print(k,'population',int((m&ok).sum()),'median box SNR',np.round(np.median(W[c]),1),'SNR>=15',np.mean(W[c]>=15).round(2),'med F',np.median(mag[c]).round(2))
    for i in rng.permutation(c)[:N[k]]:
        b=best[i]; out.append(dict(k=f'u{i}',stratum=k,det=int(b[1]),ra=float(b[3]),dec=float(b[4]),mag=float(b[5]),snr=float(b[6]),t0=float(b[7]),D=float(b[8]),dep=float(b[9])))
rng.shuffle(out); json.dump(out,open(P+'ext_sample.json','w')); print(len(out))
