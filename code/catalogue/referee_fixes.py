"""Numbers for the response to the referee. Output p3/referee_fixes.json."""
import os,sys
import json,numpy as np,os
from scipy.stats import beta
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); L=lambda f:json.load(open(R+f))
C=L('p3/cat3.json')['cat']; byid={c['id']:c for c in C}
def jeff(k,n): return [float(beta.ppf(0.025,k+0.5,n-k+0.5)) if k>0 else 0.0, float(beta.ppf(0.975,k+0.5,n-k+0.5)) if k<n else 1.0]
out={}
ecl=[c for c in C if c.get('ocvs_cls')=='ecl']; rrl=[c for c in C if c.get('ocvs_cls')=='rrlyr']
out['shape']=dict(ecl_all=[sum(c['eb_like'] for c in ecl),len(ecl)],rrl_all=[sum(c['eb_like'] for c in rrl),len(rrl)],
  ecl_clean=[sum(c['eb_like'] for c in ecl if c['clean']),sum(c['clean'] for c in ecl)],rrl_clean=[sum(c['eb_like'] for c in rrl if c['clean']),sum(c['clean'] for c in rrl)])
out['sustained_ecl']=[sum(bool(c.get('sustained')) for c in ecl),len(ecl)]
new=[c for c in C if c['new']]
br=[c for c in new if c['blend_reject']]
out['blend']=dict(n=len(br),also_band=sum(bool(c.get('scatter')) for c in br),also_not_sustained=sum(c.get('sustained') is False for c in br),removed_only_by_blend=sum(1 for c in br if c.get('sustained') and not c.get('scatter')))
out['cross_det_pairs']=[sum(c['det']!=c['detB'] for c in C),len(C)]
# OGLE 114 catalogue ECL matches vs recovery sample
og=L('p3/ogle_recov_summary_v3.json')['rows']; ogid={r['id']:r for r in og}
inrows=[c for c in ecl if c['ocvs'] in ogid]
out['ogle_reconcile']=dict(cat_ecl=len(ecl),in_recovery_footprint_sample=len(inrows),not_in_sample=len(ecl)-len(inrows),
   in_sample_counted_recovered=sum(1 for c in inrows if ogid[c['ocvs']]['rec']),in_sample_not_counted=sum(1 for c in inrows if not ogid[c['ocvs']]['rec']),recovery_total=sum(r['rec'] for r in og))
# ---- automated image grading
def grade(e):
    if not e or 'diff_off_arcsec' not in e: return None
    return bool(e['diff_off_arcsec']<0.1 and e['psf_corr']>0.6 and e['diff_snr']>10)
IG={}
for d in ('p3/img50/','p3/img3/'):
    J=L(d+'imgcheck.json')
    for r in J:
        g={ep:grade(r['epochs'].get(ep)) for ep in 'AB'}
        IG[r['k']]=dict(A=g['A'],B=g['B'],any=bool(g['A'] or g['B']),both=bool(g['A'] and g['B']),F146=r['mag'],set=d)
json.dump(IG,open(R+'p3/img_auto.json','w'))
V50=L('p3/img50/visual.json'); ids50=[int(k) for k in V50]
def tally(ids,lab):
    n=len(ids); r={}
    for k in ('A','B','any','both'):
        m=sum(1 for i in ids if IG[i][k]); r[k]=[m,n,jeff(m,n)]
    return r
out['img50_auto']=tally(ids50,'all')
faint=[i for i in ids50 if byid[i]['F146']>=22]; bright=[i for i in ids50 if byid[i]['F146']<22]
out['img50_auto_bright']=tally(bright,'b'); out['img50_auto_faint']=tally(faint,'f')
# visual categories by magnitude
def vt(ids):
    n=len(ids); eb=sum(V50[str(i)] in ('EB','EB-lc/img-inconclusive') for i in ids); bad=n-eb
    return dict(n=n,eb_consistent=[eb,jeff(eb,n)],not_eb=[bad,jeff(bad,n)])
out['img50_visual']=dict(all=vt(ids50),bright=vt(bright),faint=vt(faint))
# combined: auto-confirmed in >=1 epoch OR visual EB light curve with no contrary evidence
ebl=[c for c in C if c['new'] and c['clean'] and c['eb_like']]
out['ebl_faint_frac']=[sum(c['F146']>=22 for c in ebl),len(ebl)]
b24=[k for k,v in IG.items() if v['set']=='p3/img3/' and byid[k]['eb_like'] and byid[k]['clean']]
out['img3_ebl_auto']=dict(any=[sum(IG[k]['any'] for k in b24),len(b24)],both=[sum(IG[k]['both'] for k in b24),len(b24)])
# gold subset: non-edge minima in both epochs
gold=[c for c in ebl if not c['q']['A']['edge_min'] and not c['q']['B']['edge_min']]
out['gold']=dict(n=len(gold),edgeA=sum(c['q']['A']['edge_min'] for c in ebl),edgeB=sum(c['q']['B']['edge_min'] for c in ebl),F146_med=float(np.median([c['F146'] for c in gold])))
ecl_cl=[c for c in ecl if c['clean']]; out['gold_ecl']=[sum(1 for c in ecl_cl if not c['q']['A']['edge_min'] and not c['q']['B']['edge_min']),len(ecl_cl)]
for c in C: c['gold']=bool(c['new'] and c['clean'] and c['eb_like'] and not c['q']['A']['edge_min'] and not c['q']['B']['edge_min'])
json.dump(dict(L('p3/cat3.json'),cat=C),open(R+'p3/cat3.json','w'),default=float)
# gold purity from random 50
g50=[i for i in ids50 if byid[i]['gold']]; out['img50_gold']=dict(n=len(g50),auto_any=[sum(IG[i]['any'] for i in g50),len(g50)],visual=vt(g50))
json.dump(out,open(R+'p3/referee_fixes.json','w'),indent=1,default=float)
print(json.dumps(out,indent=0,default=float)[:4000])
