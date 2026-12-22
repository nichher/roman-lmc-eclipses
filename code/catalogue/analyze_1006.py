"""1006 (Nov 9-10, 8 filters) forced photometry for the v3 list + calibrators.
Per star: mean mags per filter (catalogue psf_flux, mag=31.4-2.5log10 as before; relative colours), normalised light curves,
amplitude per filter (P97.5-P2.5 of the normalised flux) and the blue/red amplitude ratio (pulsators: larger in the blue;
eclipses between similar stars: ~achromatic). Output p3/p1006.json + p3/lc1006/<id>.npz."""
import os,sys
import glob,re,json,os,numpy as np
from astropy.time import Time; import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); P=json.load(open(R+'p3/pos_ebl.json')); os.makedirs(R+'p3/lc1006',exist_ok=True)
geo=EarthLocation.from_geocentric(0,0,0,unit=u.m); cen=SkyCoord(80.4*u.deg,-69.55*u.deg)
D={}  # (star index, filt) -> list of (t,F,E,FL)
for fn in sorted(glob.glob(R+'p3/ext3/1006_*.npz')):
    filt=re.search(r'_(f\d+)\.npz',fn).group(1); z=np.load(fn); tt=[s.split('|') for s in z['t']]
    tu=Time([a for a,b in tt],format='isot',scale='utc',location=geo)+np.array([float(b) for a,b in tt])/2*u.s
    bjd=(tu.tdb+tu.light_travel_time(cen)).jd-2461000
    for k,i in enumerate(z['idx']):
        f=z['F'][:,k]; ok=np.isfinite(f)&(f>0)&(z['FL'][:,k]==0)
        if ok.sum()>=5: D.setdefault((int(i),filt),[]).append((bjd[ok],f[ok],z['E'][ok,k]))
FILTS=['f062','f087','f106','f129','f146','f158','f184','f213']
out={}
for i,p in enumerate(P):
    r=dict(grp=p['grp'],mag={},amp={},n={}); T=[];F=[];B=[]
    for fl in FILTS:
        L=D.get((i,fl))
        if not L: continue
        t=np.concatenate([a for a,b,c in L]); f=np.concatenate([b for a,b,c in L]); o=np.argsort(t); t,f=t[o],f[o]
        _,u_=np.unique(np.round(t,5),return_index=True); t,f=t[u_],f[u_]
        if len(f)<10: continue
        base=np.percentile(f,75); fn=f/base
        r['mag'][fl]=float(31.4-2.5*np.log10(np.median(f))); r['n'][fl]=int(len(f))
        noise=1.4826*np.median(np.abs(np.diff(fn)))/np.sqrt(2)
        r['amp'][fl]=float(np.percentile(fn,97.5)-np.percentile(fn,2.5)); r.setdefault('noise',{})[fl]=float(noise)
        T.append(t); F.append(fn); B+= [fl]*len(t)
    if T:
        np.savez_compressed(R+f"p3/lc1006/{p['id']}.npz",t=np.concatenate(T),f=np.concatenate(F),b=np.array(B))
        a=r['amp']; nz=r.get('noise',{})
        if 'f062' in a and 'f158' in a and a['f158']>6*nz.get('f158',1): r['amp_ratio']=a['f062']/a['f158']
        m=r['mag']
        if 'f087' in m and 'f213' in m: r['c87_213']=m['f087']-m['f213']
        if 'f062' in m and 'f106' in m: r['c62_106']=m['f062']-m['f106']
    out[str(p['id'])]=r
json.dump(out,open(R+'p3/p1006.json','w'))
from collections import defaultdict
S=defaultdict(list)
for r in out.values(): S[r['grp']].append(r)
for g in ('known_ecl','known_rrlyr','ebl','var'):
    L=S[g]; c=[r['c87_213'] for r in L if 'c87_213' in r]; a=[r['amp_ratio'] for r in L if 'amp_ratio' in r]
    print(g,len(L),'with colours',len(c),'F087-F213 10/50/90',np.round(np.percentile(c,[10,50,90]),2) if c else '-','| amp ratio F062/F158 n',len(a),np.round(np.percentile(a,[10,50,90]),2) if a else '-')
