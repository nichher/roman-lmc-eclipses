"""Gaia DR4 check, take 2. Small sync queries, one at a time, exponential backoff on 503/timeouts; resumable jsonl.
mode cones: per candidate (234 clean + OGLE-recovered controls) 1.5" cone on gaiadr4.gaia_source LEFT JOIN vari_summary / vari_classifier_result /
  vari_eclipsing_binary, at the real position and at a 20"-east offset (chance rate).
mode ebtiles: every gaiadr4.vari_eclipsing_binary source in the 1018 footprint, in small RA/Dec tiles (each well under the row cap)."""
import os,sys
import json,sys,os,time,urllib.request,urllib.parse,csv,io,random
U='https://gea.esac.esa.int/tap-server/tap/sync'
def tap(Q,tries=12):
    for a in range(tries):
        try:
            t=urllib.request.urlopen(U,data=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=Q)).encode(),timeout=180).read().decode()
            if t.lstrip().startswith('<'): raise IOError('html error page: '+('overloaded' if 'overloaded' in t else t[:200].replace('\n',' ')))
            return list(csv.DictReader(io.StringIO(t))),a
        except Exception as e:
            err=str(e)[:120]; time.sleep(min(90,4*2**a)*(0.7+0.6*random.random()))
    return None,err
mode,inp,out=sys.argv[1:4]
done=set()
if os.path.exists(out):
    for l in open(out): done.add(json.loads(l)['key'])
fo=open(out,'a')
if mode=='cones':
    T=json.load(open(inp))
    for x in T:
        for tag,dra in (('real',0.0),('off',20/3600/0.3486)):
            key=f"{x['id']}|{tag}"
            if key in done: continue
            ra=x['ra']+dra; de=x['dec']
            Q=f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,DISTANCE(POINT('ICRS',g.ra,g.dec),POINT('ICRS',{ra},{de}))*3600 AS sep,
 s.source_id AS vs, c.classifier_best_class_name AS cls, e.frequency AS ebf, e.derived_primary_ecl_depth AS ebd
 FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.vari_summary AS s ON s.source_id=g.source_id
 LEFT JOIN gaiadr4.vari_classifier_result AS c ON c.source_id=g.source_id
 LEFT JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id=g.source_id
 WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},{1.5/3600}))"""
            r,info=tap(Q)
            fo.write(json.dumps(dict(key=key,id=x['id'],tag=tag,rows=r,ok=r is not None,info=info,t=time.strftime('%FT%TZ',time.gmtime())))+'\n'); fo.flush()
            print(key,'ok' if r is not None else 'FAIL',info,flush=True)
elif mode=='ebtiles':
    ra0,ra1,de0,de1=79.30,81.00,-70.10,-69.05; dra,dde=0.17,0.105
    ra=ra0
    while ra<ra1-1e-9:
        de=de0
        while de<de1-1e-9:
            key=f"{ra:.3f}_{de:.3f}"
            if key not in done:
                Q=f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,e.frequency,e.derived_primary_ecl_depth,e.derived_primary_ecl_duration,e.global_ranking,e.model_type
 FROM gaiadr4.gaia_source AS g JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id=g.source_id
 WHERE g.ra BETWEEN {ra} AND {ra+dra} AND g.dec BETWEEN {de} AND {de+dde}"""
                r,info=tap(Q)
                fo.write(json.dumps(dict(key=key,rows=r,ok=r is not None,info=info,n=len(r) if r else None,t=time.strftime('%FT%TZ',time.gmtime())))+'\n'); fo.flush()
                print(key,'ok' if r is not None else 'FAIL',len(r) if r else info,flush=True)
            de+=dde
        ra+=dra

elif mode=='ebrange':  # vari_eclipsing_binary by source_id range (HEALPix level-9 pixels from inp list of level-8 pixels): primary-key index, no join
    for p8 in json.load(open(inp)):
        for sub in range(4):
            p9=p8*4+sub; key=str(p9)
            if key in done: continue
            lo=p9*64*2**35; hi=(p9+1)*64*2**35-1
            r,info=tap(f"SELECT source_id,frequency,derived_primary_ecl_depth,derived_primary_ecl_duration,global_ranking,model_type FROM gaiadr4.vari_eclipsing_binary WHERE source_id BETWEEN {lo} AND {hi}")
            fo.write(json.dumps(dict(key=key,rows=r,ok=r is not None,info=info,t=time.strftime('%FT%TZ',time.gmtime())))+'\n'); fo.flush()
            print(key,'ok' if r is not None else 'FAIL',len(r) if r is not None else info,flush=True)
elif mode=='pos':  # positions for a list of source_ids (gaia_source primary key)
    ids=json.load(open(inp))
    for a in range(0,len(ids),250):
        key=f'b{a}'
        if key in done: continue
        r,info=tap("SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ("+','.join(map(str,ids[a:a+250]))+")")
        fo.write(json.dumps(dict(key=key,rows=r,ok=r is not None,info=info))+'\n'); fo.flush(); print(key,'ok' if r is not None else 'FAIL',flush=True)
elif mode=='cones2':  # indexed cone on gaia_source, then vari tables by source_id
    T=json.load(open(inp))
    for x in T:
        for tag,dra in (('real',0.0),('off',20/3600/0.3486)):
            key=f"{x['id']}|{tag}"
            if key in done: continue
            ra=x['ra']+dra; de=x['dec']
            r,info=tap(f"SELECT source_id,ra,dec,phot_g_mean_mag,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{de}))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{1.5/3600}))")
            V=None
            if r:
                ids=','.join(z['source_id'] for z in r)
                V={}
                for tab,cols in (('vari_summary','source_id'),('vari_classifier_result','source_id,classifier_best_class_name'),('vari_eclipsing_binary','source_id,frequency,derived_primary_ecl_depth')):
                    q,i2=tap(f"SELECT {cols} FROM gaiadr4.{tab} WHERE source_id IN ({ids})"); V[tab]=q
                    if q is None: info=f'{tab} failed: {i2}'
            fo.write(json.dumps(dict(key=key,id=x['id'],tag=tag,src=r,vari=V,ok=r is not None and V is not None and all(v is not None for v in V.values()),info=info,t=time.strftime('%FT%TZ',time.gmtime())))+'\n'); fo.flush()
            print(key,'ok' if r is not None else 'FAIL',len(r) if r else info,flush=True)
elif mode=='pixsrc':  # per HEALPix-9 pixel: gaia_source astrometry (G<21.5), vari_summary ids, classifier
    for p9 in json.load(open(inp)):
        lo=p9*64*2**35; hi=(p9+1)*64*2**35-1
        for tab,Q in (('src',f"SELECT source_id,ra,dec,phot_g_mean_mag,parallax,parallax_error,pmra,pmdec FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo} AND {hi} AND phot_g_mean_mag<21.5"),
                      ('vs',f"SELECT source_id FROM gaiadr4.vari_summary WHERE source_id BETWEEN {lo} AND {hi}"),
                      ('cls',f"SELECT source_id,classifier_best_class_name FROM gaiadr4.vari_classifier_result WHERE source_id BETWEEN {lo} AND {hi}")):
            key=f'{p9}_{tab}'
            if key in done: continue
            r,info=tap(Q)
            fo.write(json.dumps(dict(key=key,rows=r,ok=r is not None,info=info))+'\n'); fo.flush(); print(key,'ok' if r is not None else 'FAIL',len(r) if r else info,flush=True)
