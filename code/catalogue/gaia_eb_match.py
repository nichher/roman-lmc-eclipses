"""Match the complete Gaia DR4 vari_eclipsing_binary list in the field (source_id-range queries) to (a) our new candidates,
(b) OGLE EBs in the footprint, (c) all our light-curve stars (Gaia DR4 EB recovery by our pipeline)."""
import os,sys
import json,numpy as np,glob
from scipy.spatial import cKDTree
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')
E={}
for l in open(R+'p3/gaia/eb_range.jsonl'):
    for r in json.loads(l)['rows'] or []: E[int(r['source_id'])]=r
for l in open(R+'p3/gaia/eb_pos.jsonl'):
    for r in json.loads(l)['rows'] or []: E[int(r['source_id'])].update(ra=float(r['ra']),dec=float(r['dec']),G=float(r['phot_g_mean_mag']) if r['phot_g_mean_mag'] else np.nan)
E=[e for e in E.values() if 'ra' in e]; cd=np.cos(np.radians(-69.55))
TE=cKDTree(np.c_[[e['ra']*cd for e in E],[e['dec'] for e in E]])
import os; V3=os.environ.get('V3')=='1'
new=[dict(c,mag=c['F146']) for c in json.load(open(R+'p3/cat3.json'))['cat'] if c['new'] and c['clean']] if V3 else json.load(open(R+'p2/lmc_new_clean.json'))
def m(ra,de,r=1.0):
    d,j=TE.query([ra*cd,de]); return (E[j],d*3600) if d*3600<r else (None,d*3600)
real=[m(c['ra'],c['dec']) for c in new]; off=[m(c['ra']+20/3600/cd,c['dec']) for c in new]
print('Gaia DR4 EBs with positions',len(E),' G range',np.nanpercentile([e['G'] for e in E],[5,50,95]).round(1))
print('new candidates matched to a DR4 EB within 1":',sum(x[0] is not None for x in real),' offset control:',sum(x[0] is not None for x in off))
hits=[(c.get('k',c.get('id')),round(c['mag'],2),x[0]['source_id'],round(x[1],2),round(1/float(x[0]['frequency']),4) if x[0]['frequency'] else None,x[0]['G']) for c,x in zip(new,real) if x[0]]
print(hits)
# OGLE EBs in footprint vs Gaia
O=json.load(open(R+('p3/ogle_recov_summary_v3.json' if V3 else 'p3/ogle_recov_summary.json')))['rows']
og=[m(o['ra'],o['dec']) for o in O]; print('OGLE footprint EBs',len(O),'also Gaia DR4 EB',sum(x[0] is not None for x in og))
# Gaia EBs inside our footprint with light curves in both epochs, and our recovery of them
S2=[]
for f in sorted(glob.glob(R+('p3/res3' if V3 else 'p2/res')+'/*/o/1018_*/stars.npz')):
    z=np.load(f); S2.append(z['cols'])
S2=np.vstack(S2); n=list(z['names']); ix={k:i for i,k in enumerate(n)}
g0=S2[S2[:,ix['group']]==0]; g1=S2[S2[:,ix['group']]==1]
T0=cKDTree(np.c_[g0[:,0]*cd,g0[:,1]]); T1=cKDTree(np.c_[g1[:,0]*cd,g1[:,1]])
inf=[];
for e in E:
    p=[e['ra']*cd,e['dec']]
    if len(T0.query_ball_point(p,3/3600))<5 or len(T1.query_ball_point(p,3/3600))<5: continue
    j0=T0.query_ball_point(p,0.4/3600); j1=T1.query_ball_point(p,0.4/3600)
    if not j0 or not j1: inf.append(dict(e,lc=False)); continue
    a=g0[j0][np.argmin(g0[j0][:,ix['mag']])]; b=g1[j1][np.argmin(g1[j1][:,ix['mag']])]
    inf.append(dict(e,lc=True,F146=float(a[ix['mag']]),s0=float(a[ix['se_snr']]),s1=float(b[ix['se_snr']])))
L=[x for x in inf if x['lc']]
print('Gaia DR4 EBs in footprint',len(inf),'with LCs',len(L),'recovered (SNR>=15 both epochs)',sum(x['s0']>=15 and x['s1']>=15 for x in L))
json.dump(dict(n_dr4_eb=len(E),new_match=hits,new_match_n=len(hits),offset_n=sum(x[0] is not None for x in off),ogle_also_gaia=sum(x[0] is not None for x in og),
               gaia_in_fp=len(inf),gaia_in_fp_lc=len(L),gaia_rec=sum(x['s0']>=15 and x['s1']>=15 for x in L)),open(R+('p3/gaia/gaia_eb_match_v3.json' if V3 else 'p3/gaia/gaia_eb_match.json'),'w'),indent=1,default=str)
