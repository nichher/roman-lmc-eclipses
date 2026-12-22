import os,sys
import sys,csv; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','compare'))
from load import *; from scipy.spatial import cKDTree
X=json.load(open(P+'xmatch_r0.3.json')); E=ours(); xy=np.array([[x['ra']*CD,x['dec']] for x in E]); no=np.array([x['level']==0 for x in X])
def tsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#']; h=[c.strip() for c in L[0]]; o=[]
    for r in L[1:]:
        try: o.append((float(r[h.index('_RAJ2000')]),float(r[h.index('_DEJ2000')])))
        except (ValueError,IndexError): pass
    return o
T={f.split('/')[-1]:tsv(f) for f in glob.glob(P+'dl_viz/*.tsv')}
try: T['simbad']=[(float(r['ra']),float(r['dec'])) for r in csv.DictReader(open(P+'dl_viz/simbad.csv'))]
except Exception as e: print('simbad',e)
for k,L in T.items():
    if not L: print(k,'empty'); continue
    a=np.array(L); t=cKDTree(np.c_[a[:,0]*CD,a[:,1]]); d=t.query(xy)[0]*3600; s=np.mean([(t.query(xy+np.array([20*np.cos(q),20*np.sin(q)])/3600)[0]*3600<1).sum() for q in np.arange(8)*np.pi/4])
    print(k,len(L),'ours <1":',(d<1).sum(),'<0.5":',(d<.5).sum(),'shifted <1":',s,'unlisted-16 <1":',(d[no]<1).sum())
