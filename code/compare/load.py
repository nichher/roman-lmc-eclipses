"""Load our list and every public Roman-1018 variable list (untrusted data read as text/parquet only)."""
import os,sys
import csv,json,re,glob,numpy as np
P=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),'')+'p4/'; R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); CD=np.cos(np.radians(-69.55))
def rd(f): return list(csv.DictReader(open(f,encoding='utf-8')))
def fl(x):
    try: return float(x)
    except (TypeError,ValueError): return float('nan')
def ours():
    c=json.load(open(R+'p3/cat3.json'))['cat']; return [x for x in c if x['new'] and x['clean'] and x['eb_like']]
def cats():
    import pyarrow.parquet as pq
    o={}
    v=pq.read_table(P+'dl_vishnu/variables.parquet').to_pylist()
    o['vishnu']=[dict(id=x['source_id'],ra=x['ra'],dec=x['dec'],mag=x['f146_ab_mag_median'],cls=x['class_guess'],P=x['ls_peak_period_d'] if x['class_guess']=='periodic_candidate' else float('nan')) for x in v]
    g=lambda f,cl,idk='id':[dict(id=x.get(idk) or x.get('det','')+':'+x.get('sid',''),ra=float(x['ra']),dec=float(x['dec']),mag=fl(x.get('f146') or x.get('mag')),cls=cl or x['cls'],P=fl(x.get('P_h'))/24,t=fl(x.get('t_mid_mjd') or x.get('t_mid')),depth=fl(x.get('depth'))) for x in rd(P+'x_cao/'+f)]
    o['cao_ecl']=g('eclipse_events.csv','eclipse_event')
    L={x['id']:x['class'] for x in rd(P+'dl_skydex/x/ledger_2074.csv')}
    for x in o['cao_ecl']: x['sky']=L.get(x['id'])
    o['cao_per']=sum((g(f'periodic_{k}.csv',None) for k in ('ea','ew','rot_ell','rrl','uncl','dsct_dateA_confirmed','dsct_dateA_not_confirmed','dsct_dateA_not_measurable')),[])
    o['cao_dipA']=g('dips_dateA_only_unvetted.csv','dipA_unvetted','name')
    o['cao_slow']=g('slow_variables.csv','slow'); o['cao_rej']=g('rejected_periodic.csv','rejected')
    h=lambda f,cl:[dict(id=x['id'],ra=float(x['ra_deg']),dec=float(x['dec_deg']),mag=fl(x.get('f146_ab') or x.get('f146_ab_mean')),cls=x.get('group') or x.get('grade') or cl,P=fl(x.get('period_days')),depth=fl(x.get('depth_percent'))/100) for x in rd(P+f)]
    o['bn_faint']=h('dl_bn_faint/stars.csv','eclipse'); o['bn_bright']=h('dl_bn_bright/stars.csv',None); o['bn_ngc1916']=h('dl_bn_ngc/stars.csv',None)
    s=lambda a,b,c,d,e,f:(15*(a+b/60+c/3600),-(d+e/60+f/3600))
    o['singles']=[dict(id='ROUS-LMC-0001',ra=80.4330350,dec=-69.2335269,cls='eclipse',P=float('nan'),mag=float('nan'))]+[dict(id=i,ra=p[0],dec=p[1],cls='eclipse',P=q,mag=float('nan')) for i,p,q in (('BN25249155',s(5,21,52.29,69,27,48.8),0.98993),('BN25276047',s(5,21,37.09,69,14,20.34),0.496555))]
    o['scope']=[]
    for x in rd(P+'dl_scope/m_eye_labels.csv'):
        m=re.fullmatch(r'Roman-J(\d\d)(\d\d)(\d\d\.\d+)-(\d\d)(\d\d)(\d\d\.\d+)',x['name'])
        if m:
            q=s(*map(float,m.groups())); o['scope'].append(dict(id=x['name'],ra=q[0],dec=q[1],mag=fl(x['mag']),cls=x['light_curve_class'],conf=x['confidence'],P=fl(x['period_h'])/24 if x['light_curve_class'] in('EA','EB','EW','sinusoidal','sawtooth','periodic') else float('nan'),pst=x['period'],blend=x['blend']))
    sk=[]
    for f in glob.glob(P+'dl_skydex/g/findings/roman-*.md'):
        t=open(f,encoding='utf-8',errors='replace').read(); n=f.split('/')[-1][:-3]
        for a,b in re.findall(r'(?<![\d.])((?:79|80|81)\.\d{4,})[°,\s|"\'a-z_:]{1,30}?([-−]69\.\d{4,}|[-−]70\.\d{4,})',t): sk.append(dict(id=n,ra=float(a),dec=float(b.replace('−','-')),cls='skydex_text',P=float('nan'),mag=float('nan')))
        for a in re.findall(r'(?:J|RLMC\w* )?0?5:?(1[5-9]|2[0-9]):?(\d\d(?:\.\d+)?)[, ]*[-−]6?9:?(\d\d):?(\d\d(?:\.\d+)?)',t): pass
    if sk: o['skydex_text']=sk   # optional text scrape of a skydex clone; adds no star-level result
    return o
