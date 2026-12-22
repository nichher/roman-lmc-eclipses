import os,sys
import json,os,numpy as np
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); SUF=os.environ.get('SUF','')
O=json.load(open(R+f'p3/ogle_recov{SUF}.json'))
win={'0':(2461374.47516,2461375.3587),'1':(2461362.1771,2461362.46393)}
def cov(o,g,m=0.05):
    a,b=win[g]; best=None
    for ph,dI in ((0,o['dI']),(0.5,o['dI2'])):
        if not np.isfinite(dI or np.nan): continue
        k0=np.ceil((a-m-o['T0'])/o['P']-ph); k1=np.floor((b+m-o['T0'])/o['P']-ph)
        if k1>=k0: best=max(best or 0,dI)
    return best   # deepest eclipse (I mag) predicted inside the window, or None
fp=[o for o in O if o['g']['0']['nfp']>=5 and o['g']['1']['nfp']>=5]
lc=[o for o in fp if 'mag' in o['g']['0'] and 'mag' in o['g']['1'] and o['g']['0']['snr']>0 and o['g']['1']['snr']>0]
for o in fp:
    o['has_lc']=o in lc
    o['c0']=cov(o,'0'); o['c1']=cov(o,'1'); o['covered']=o['c0'] is not None and o['c1'] is not None
    o['rec']=o['has_lc'] and o['g']['0']['snr']>=15 and o['g']['1']['snr']>=15
    if o['has_lc']: o['F146']=o['g']['0']['mag']
    o['dfrac']=1-10**(-0.4*min(o['c0'],o['c1'])) if o['covered'] else np.nan
    if o['rec']:
        o['dt']=[min(abs(o['g'][g]['dt_prim']),abs(o['g'][g]['dt_sec'])) for g in '01']
print('footprint',len(fp),'with LC both epochs',len(lc),'covered (pred. eclipse in both windows)',sum(o['covered'] for o in fp),
      'covered&LC',sum(o['covered'] and o['has_lc'] for o in fp))
rec=[o for o in fp if o['rec']]
print('recovered',len(rec),'of which covered',sum(o['covered'] for o in rec))
dts=np.array([max(o['dt']) for o in rec]); print('timing |dt| (d) worst-epoch: median %.3f, <0.1: %d/%d'%(np.median(dts),(dts<0.1).sum(),len(dts)))
print([ (o['id'],round(o['P'],2),[round(x,2) for x in o['dt']]) for o in rec if not o['covered']])
C=[o for o in fp if o['covered'] and o['has_lc']]
def tab(key,edges,lab,S=C):
    rows=[]
    for a,b in zip(edges[:-1],edges[1:]):
        s=[o for o in S if a<=o[key]<b]; r=sum(o['rec'] for o in s)
        rows.append((f'{lab} {a}-{b}',len(s),r,round(r/len(s),2) if s else None))
    return rows
res={}
res['F146']=tab('F146',[16,18,19,20,20.5,21,21.5,22,23],'F146')
res['depth']=tab('dfrac',[0,0.03,0.06,0.1,0.2,0.4,1.0],'depth')
res['P']=tab('P',[0,0.5,1,2,5,10,30,1000],'P')
# deep enough + bright enough subset
good=[o for o in C if o['dfrac']>=0.1 and o['F146']<21]
print('covered, depth>=10%, F146<21:',len(good),'recovered',sum(o['rec'] for o in good))
res['P_all_footprint']=tab('P',[0,0.5,1,2,5,10,30,1000],'P',[o for o in fp if o['has_lc']])
for k,v in res.items():
    print(k); [print('  ',r) for r in v]
miss=[o for o in good if not o['rec']]
print('missed bright deep covered:',[(o['id'],round(o['F146'],2),round(o['dfrac'],2),round(o['P'],2),round(o['g']['0']['snr'],1),round(o['g']['1']['snr'],1),round(o['g']['0']['sep'],2),o['g']['0']['nwithin']) for o in miss])
json.dump(dict(n_fp=len(fp),n_lc=len(lc),n_cov=sum(o['covered'] for o in fp),n_cov_lc=len(C),n_rec=len(rec),tables=res,
               rows=[{k:o.get(k) for k in ('id','ra','dec','P','T0','dI','dI2','type','F146','has_lc','covered','dfrac','rec','dt')}|{'snr0':o['g']['0'].get('snr'),'snr1':o['g']['1'].get('snr')} for o in fp]),
          open(R+f'p3/ogle_recov_summary{SUF}.json','w'),default=float,indent=0)
