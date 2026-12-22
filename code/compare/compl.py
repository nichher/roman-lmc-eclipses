"""Injection completeness with counts, over the magnitude range actually searched and weighted to the candidates; cluster error by detector; numbers quoted in the draft."""
import os,sys
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *
Z=np.load(R+'p3/ebinj_chain.npz'); X={k:Z[k] for k in Z.files}; d=X['cov']&(X['dep']>=.1); S=['st_detected','st_sustained','st_noband','st_catalogue','st_gold']; out={}
def row(m): n=int(m.sum()); return dict(n=n,**{s[3:]:int((m&X[s]).sum()) for s in S})
print('injected',len(X['P']),'usable',X['ok'].sum(),'covered',X['cov'].sum(),'deep covered',d.sum()); out['all']=row(d); print(row(d)); b=[16,18,20,21,21.5,22,22.5,23.01]
out['mag']=[]
for a,c in zip(b[:-1],b[1:]): r=row(d&(X['mag']>=a)&(X['mag']<c)); out['mag'].append((a,c,r)); print(a,c,r,'det %.2f cat %.2f'%(r['detected']/r['n'],r['catalogue']/r['n']))
F=np.array([x['F146'] for x in ours()]); w=np.histogram(F,b)[0]/len(F); print('candidate mag weights',w.round(3),'max inj mag',np.nanmax(X['mag'][X['ok']]),'cands >23:',(F>23).sum())
f=lambda s:sum(wi*r[s]/r['n'] for wi,(_,_,r) in zip(w,out['mag'])); out['weighted']={s[3:]:f(s[3:]) for s in S}; print('weighted to candidate magnitudes',{k:round(v,3) for k,v in out['weighted'].items()})
m=X['ok']&(X['dep']>=.1); out['P']=[]
for lab,q in (('F<21.5',X['mag']<21.5),('F>=21.5',X['mag']>=21.5)):
    for a,c in((.25,.5),(.5,1),(1,2),(2,5),(5,30)):
        u=m&q&(X['P']>=a)&(X['P']<c); r=[lab,a,c,int(u.sum()),int((u&X['cov']).sum()),int((u&X['st_detected']).sum()),int((u&X['st_catalogue']).sum())]; out['P'].append(r); print(r,'cov %.2f cat|all %.3f cat|cov %.2f'%(r[4]/r[3],r[6]/r[3],r[6]/max(r[4],1)))
u=d&X['st_noband']; sk=X['skewA']<-.75; fr=X['fr']<.8; print('shape on deep covered clean',u.sum(),'pass',(u&sk&fr).sum(),'skew only fail',(u&~sk&fr).sum(),'flip only fail',(u&sk&~fr).sum(),'both',(u&~sk&~fr).sum()); out['shape']=[int(u.sum()),int((u&sk&fr).sum()),int((u&~sk&fr).sum()),int((u&sk&~fr).sum()),int((u&~sk&~fr).sum())]
# relax: catalogue without the shape cut
for s,nm in((-.75,'as is'),(-.5,''),(-.25,''),(0,'')): print('skew<',s,'fr<.8 recovers',((u&(X['skewA']<s)&fr).sum()/d.sum()).round(3),' no flip cut',((u&(X['skewA']<s)).sum()/d.sum()).round(3))
json.dump(out,open(P+'compl.json','w'),indent=1)
