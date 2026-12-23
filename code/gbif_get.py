"""Dates of museum specimens per state from GBIF. usage: gbif_get.py -> gbif/<taxon>_<state>.json (date: count)"""
import json,os,time,urllib.request,urllib.parse,concurrent.futures as cf
os.makedirs('gbif',exist_ok=True)
SP={'Scaphiopus couchii':0,'Spea bombifrons':0,'Spea multiplicata':0,'Anaxyrus cognatus':0,'Anaxyrus debilis':0,'Incilius alvarius':0,'Anaxyrus punctatus':0,'Spea hammondii':0,'Scaphiopus holbrookii':0,'Spea intermontana':0,'Gastrophryne olivacea':0,'Anaxyrus woodhousii':0,'Anaxyrus speciosus':0}
ST=['Arizona','New Mexico','Texas','Oklahoma','Colorado','Kansas','Nebraska','Utah','Sonora','Chihuahua','Coahuila','Durango','Tamaulipas','Nuevo León','San Luis Potosí','Zacatecas','Sinaloa','Baja California Sur']
def J(u):
    for k in range(5):
        try: return json.load(urllib.request.urlopen(u,timeout=60))
        except Exception as e: time.sleep(3+3*k); err=e
    raise err
def one(a):
    t,key,s=a; f=f'gbif/{t}_{s}.json'
    if os.path.exists(f): return
    D={}; off=0
    while True:
        q=[(('orderKey' if t=='Anura' else 'speciesKey'),key),('stateProvince',s),('basisOfRecord','PRESERVED_SPECIMEN'),('limit',0),('facet','eventDate'),('facetLimit',1000),('facetOffset',off)]; c=J('https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(q)); c=c['facets'][0]['counts'] if c['facets'] else []
        for x in c: D[x['name']]=x['count']
        if len(c)<1000: break
        off+=1000
    json.dump(D,open(f,'w')); return t,s,len(D)
if __name__=='__main__':
    K={t:J('https://api.gbif.org/v1/species/match?'+urllib.parse.urlencode({'name':t}))['speciesKey'] for t in SP}; print(K)
    W=[('Anura',952,s) for s in ST]+[(t,k,s) for t,k in K.items() for s in ST]
    with cf.ThreadPoolExecutor(3) as p:
        for r in p.map(one,W):
            if r and r[0] in ('Anura','Scaphiopus couchii'): print(*r,flush=True)
    print('DONE')
