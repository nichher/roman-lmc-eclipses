"""Exposure times for program 1018 (detector 01 catalogs; exposures are common to all detectors): prefix -> BJD-2461000, pointing."""
import os,sys
import sys,json,concurrent.futures as cf,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','search'))
from rcat import RangeFile,META
import pyarrow.parquet as pq
from astropy.time import Time; import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
ns=[l.strip() for l in open(os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')+'p2/l4_1018.txt') if '_wfi01_f146_cat' in l]
def m(n):
    for a in range(3):
        try:
            md=pq.ParquetFile(RangeFile(f'https://stpubdata.s3.amazonaws.com/roman/public/1018/L4/{n}')).schema_arrow.metadata
            return n,{k.split('.')[-1]:md[k.encode()].decode() for k in META if k.encode() in md}
        except Exception as e: err=e
    return n,None
with cf.ThreadPoolExecutor(24) as ex: R=list(ex.map(m,ns))
R=[(n,d) for n,d in R if d]
geo=EarthLocation.from_geocentric(0,0,0,unit=u.m); cen=SkyCoord(80.4*u.deg,-69.55*u.deg)
tu=Time([d['start_time'] for n,d in R],format='isot',scale='utc',location=geo)+np.array([float(d['exposure_time']) for n,d in R])/2*u.s
bjd=(tu.tdb+tu.light_travel_time(cen)).jd-2461000
out=[dict(prefix=n.split('_wfi')[0],t=float(b),**d) for (n,d),b in zip(R,bjd)]
json.dump(sorted(out,key=lambda x:x['t']),open(os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')+'p3/img/expmeta.json','w'),indent=0)
print(len(out))
