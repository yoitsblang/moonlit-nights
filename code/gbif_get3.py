import sys; sys.argv=['x']; import gbif_get as g, concurrent.futures as cf, urllib.parse, json, os, time
ST=g.ST+['California','Nevada']; N={'Hypsiglena':'GENUS','Rhinocheilus lecontei':'SPECIES','Arizona elegans':'SPECIES','Crotalus atrox':'SPECIES','Crotalus scutulatus':'SPECIES','Crotalus cerastes':'SPECIES','Masticophis flagellum':'SPECIES','Thamnophis elegans':'SPECIES','Pituophis catenifer':'SPECIES','Coleonyx variegatus':'SPECIES','Lampropeltis getula':'SPECIES','Crotalus viridis':'SPECIES','Tantilla':'GENUS','Salvadora':'GENUS','Colubridae':'FAMILY','Viperidae':'FAMILY','Elapidae':'FAMILY','Leptotyphlopidae':'FAMILY'}
def one(a):
    t,key,s=a; f=f'gbif/{t}_{s}.json'
    if os.path.exists(f): return
    D={}
    for y in ('1900,1949','1950,1969','1970,1989','1990,2025'):
      off=0
      while True:
        c=g.J('https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode([('taxonKey',key),('year',y),('stateProvince',s),('basisOfRecord','PRESERVED_SPECIMEN'),('limit',0),('facet','eventDate'),('facetLimit',1000),('facetOffset',off)])); c=c['facets'][0]['counts'] if c['facets'] else []
        for x in c: D[x['name']]=x['count']
        if len(c)<1000: break
        off+=1000
    json.dump(D,open(f,'w')); return t,s,len(D)
K={}
for t,r in N.items():
    m=g.J('https://api.gbif.org/v1/species/match?'+urllib.parse.urlencode({'name':t,'rank':r,'kingdom':'Animalia','class':'Squamata' })); K[t]=m.get('usageKey'); print(t,m.get('usageKey'),m.get('scientificName'),m.get('status'),m.get('species'),flush=True)
W=[(t,k,s) for t,k in K.items() if k for s in ST]
with cf.ThreadPoolExecutor(3) as p:
    n=sum(1 for r in p.map(one,W) if r); print('files',n)
print('DONE')
