import urllib.request,urllib.parse,json,time,re
from core import ST
A='https://api.gbif.org/v1/occurrence/search?'
K={'Scaphiopus couchii':0,'Spea bombifrons':0,'Spea multiplicata':0,'Hypsiglena':0,'Rhinocheilus lecontei':0,'Arizona elegans':0}
def get(u): return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-check'}),timeout=30).read())
out={}
for t in K:
    k=get('https://api.gbif.org/v1/species/match?'+urllib.parse.urlencode({'name':t,'kingdom':'Animalia','class':'Amphibia' if t[0]=='S' else 'Reptilia'})); k=k.get('acceptedUsageKey') or k['usageKey']
    base=[('taxonKey',k),('basisOfRecord','PRESERVED_SPECIMEN'),('limit',0)]+[('stateProvince',s) for s in ST]
    r=get(A+urllib.parse.urlencode(base+[('facet','institutionCode'),('facetLimit',12)]))
    I=[(c['name'],c['count']) for c in r['facets'][0]['counts']]; print(t,k,r['count'],I,flush=True)
    for n,c in I[:9]:
        r=get(A+urllib.parse.urlencode(base+[('institutionCode',n),('facet','eventDate'),('facetLimit',5000)]))
        out[t+'|'+n]={c['name']:c['count'] for c in r['facets'][0]['counts']} if r['facets'] else {}
        time.sleep(.2)
json.dump(out,open('inst.json','w'))
