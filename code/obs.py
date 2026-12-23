"""Scrambled observer codes for the timed sightings -> times/obs.pkl (names are never written)"""
import sys; sys.argv=['x']; import gbif_get as g,urllib.parse,pickle,hashlib,os,concurrent.futures as cf
SALT=os.urandom(16); INAT='50c9509d-22c7-4a22-a47d-8c48425ef4a7'; O={}
def page(a): return g.J('https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode({'taxonKey':a[0],'datasetKey':INAT,'year':'2008,2026','limit':300,'offset':a[1]}))
for t in ('Phyllorhynchus','Coleonyx variegatus','Crotalus cerastes','Arizona elegans','Rhinocheilus lecontei','Hypsiglena'):
    k=g.J('https://api.gbif.org/v1/species/match?'+urllib.parse.urlencode({'name':t,'kingdom':'Animalia'}))['usageKey']; d=page((k,0)); D=[d]
    with cf.ThreadPoolExecutor(3) as p: D+=list(p.map(page,[(k,o) for o in range(300,d['count'],300)]))
    for d in D:
        for x in d['results']: O[str(x['key'])]=hashlib.sha256(SALT+(x.get('recordedBy') or str(x['key'])).encode()).hexdigest()[:12]
    print(t,len(O),flush=True)
pickle.dump(O,open('times/obs.pkl','wb')); print('DONE')
