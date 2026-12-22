import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *; from scipy.stats import beta
J=lambda k,n:(round(float(beta.ppf(.025,k+.5,n-k+.5)),4),round(float(beta.ppf(.975,k+.5,n-k+.5)),4)); print('31/34',J(31,34))
from scipy.spatial import cKDTree
# flipped pairs: is storage selected on the real channel?
S=[]; keys={}
for f in sorted(glob.glob(R+'p3/res3/*/o/1018_*/stars.npz')):
    det=int(f.split('1018_')[-1].split('/')[0]); z=np.load(f); n=list(z['names']); c=z['cols'][:,[n.index(k) for k in('ra','dec','se_snr','se_snr_f','group','i')]]; c=c[(c[:,2]>=10)|(c[:,3]>=10)]; keys[det]=set(np.load(f.replace('stars','lc_top')).files); S.append(np.c_[c,np.full(len(c),det)])
S=np.vstack(S); a=S[(S[:,4]==0)&(S[:,3]>=15)]; b=S[S[:,4]==1]; T=cKDTree(np.c_[b[:,0]*CD,b[:,1]]); d,j=T.query(np.c_[a[:,0]*CD,a[:,1]],distance_upper_bound=.15/3600); m=np.isfinite(d); a,b=a[m],b[j[m]]; k=b[:,3]>=15; a,b=a[k],b[k]
st=np.array([('4017_-3478_%d'%x[5] in keys[int(x[6])]) and ('4019_-3478_%d'%y[5] in keys[int(y[6])]) for x,y in zip(a,b)]); r=np.minimum(a[:,2],b[:,2]); print('flipped pairs',len(a),'stored',st.sum(),'stored with real SNR>=12 both',(st&(r>=12)).sum(),'not stored with real>=12',(~st&(r>=12)).sum(),'min real among stored',r[st].min() if st.any() else None)
fr=np.minimum(a[:,3],b[:,3]); mx=np.maximum(a[:,2],b[:,2]); print('symmetric ratio cut (real/flipped<0.8) passed by',(mx/fr<.8).sum(),'of all',len(a),'; of stored',(st&(mx/fr<.8)).sum())
# FMIN: injections whose eclipse floor falls below the 23.5 mag flux floor applied to real data before the search
Z=np.load(R+'p3/ebinj_chain.npz'); q=Z['cov']&(Z['dep']>=.1); fl=Z['mag']-2.5*np.log10(1-Z['dep']); w=q&(fl>23.5); print('deep covered injections reaching below 23.5 in eclipse',w.sum(),'of',q.sum(),'catalogue',(w&Z['st_catalogue']).sum(),'of',(q&Z['st_catalogue']).sum()); E=ours(); print('candidates whose dip floor is fainter than 23.3',sum(x['F146']-2.5*np.log10(max(1-max(x['depA'],x['depB']),.01))>23.3 for x in E))
