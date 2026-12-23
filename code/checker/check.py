import urllib.request,urllib.parse,json,random,datetime as dt,re,time,numpy as np
from load import load
from moon import *
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-check'}),timeout=25).read().decode()
o=load(); random.seed(12345)
A='https://api.gbif.org/v1/'
tk={}
def key(t):
    if t not in tk:
        m=json.loads(get(A+'species/match?'+urllib.parse.urlencode({'name':t,'class':'Amphibia' if t.split()[0] in('Anura','Anaxyrus','Spea','Scaphiopus','Incilius','Gastrophryne') else 'Reptilia','kingdom':'Animalia'})))
        tk[t]=(m.get('usageKey'),m.get('acceptedUsageKey'),m.get('scientificName'),m.get('rank'),m.get('matchType'))
    return tk[t]
ks=[k for k in o if len(o[k][0])>30]
for i in range(6):
    k=random.choice(ks); d=random.choice(sorted(o[k][0])); 
    K=key(k[0]); u=K[1] or K[0]
    q=lambda **a: json.loads(get(A+'occurrence/search?'+urllib.parse.urlencode(dict(taxonKey=u,stateProvince=k[1],basisOfRecord='PRESERVED_SPECIMEN',limit=0,**a))))['count']
    print(k,d,'file',o[k][0][d],'api',q(eventDate=str(d)),'| file total',o[k][1],'api total(any date)',q(),K,flush=True)
# Horizons: Tucson-ish site, 4 epochs
for (lat,lon,t) in [(32.8,-111.,'1955-07-28'),(30.8,-100.5,'1983-04-10'),(34.,-116.5,'2010-09-20'),(32.8,-111,'1938-08-05')]:
    jd=float(jd_evening(dt.date.fromisoformat(t).toordinal(),lon))
    p={'format':'text','COMMAND':"'301'",'EPHEM_TYPE':"'OBSERVER'",'CENTER':"'coord@399'",'COORD_TYPE':"'GEODETIC'",'SITE_COORD':f"'{lon},{lat},0.5'",'TLIST':f"'{jd:.6f}'",'QUANTITIES':"'4,10,23'",'CSV_FORMAT':"'YES'",'OBJ_DATA':"'NO'"}
    r=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(p)); m=re.search(r'\$\$SOE(.*?)\$\$EOE',r,re.S)
    a,i,e=moon(jd,lat,lon); print(t,jd,'mine alt %.2f ill %.3f elong %.1f'%(a,i,e),'| JPL',m.group(1).strip() if m else r[-500:],flush=True); time.sleep(1)
