"""Load OGLE OCVS ident files (ecl, rrlyr, dsct, cep, t2cep, acep, hb, lpv) in the 1018 box -> p3/ocvs_box.json (id, class, ra, dec)."""
import os,sys
import re,json
R=os.path.join(os.environ.get('ROMAN_LMC_DIR','work'),''); out=[]
pat=re.compile(r'(OGLE-LMC-[A-Z0-9]+-\d+).*?(\d\d):(\d\d):(\d\d\.\d+)\s+([+-]\d\d):(\d\d):(\d\d\.\d+)')
for f in ('ecl','rrlyr','dsct','cep','t2cep','acep','hb','lpv'):
    try: L=open(R+f'dl_ocvs/{f}.dat',errors='replace').read().split('\n')
    except FileNotFoundError: continue
    n=0
    for l in L:
        m=pat.search(l)
        if not m: continue
        ra=15*(int(m.group(2))+int(m.group(3))/60+float(m.group(4))/3600); s=-1 if m.group(5).startswith('-') else 1
        de=s*(abs(int(m.group(5)))+int(m.group(6))/60+float(m.group(7))/3600)
        if 79.2<ra<81.1 and -70.15<de<-69.0: out.append(dict(id=m.group(1),cls=f,ra=ra,dec=de)); n+=1
    print(f,n)
json.dump(out,open(R+'p3/ocvs_box.json','w'))
