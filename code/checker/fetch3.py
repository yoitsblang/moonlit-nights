import urllib.request,urllib.parse,json,time,collections
from core import ST
B='https://api.gbif.org/v1/'
def get(u):
    for k in range(3):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-check'}),timeout=40).read())
        except Exception as e: err=e; time.sleep(3)
    raise err
G3={'Phyllorhynchus':['Phyllorhynchus'],'Shovel-nosed':['Chionactis','Chionactis occipitalis','Chionactis palarostris','Chionactis annulata','Sonora occipitalis','Sonora annulata','Sonora palarostris'],'Trimorphodon':['Trimorphodon']}
out={}
for g,names in G3.items():
    keys={}
    for n in names:
        m=get(B+'species/match?'+urllib.parse.urlencode({'name':n,'kingdom':'Animalia','class':'Reptilia','strict':'true'}))
        print(g,n,{k:m.get(k) for k in('usageKey','acceptedUsageKey','scientificName','rank','status','matchType')},flush=True)
        if m.get('usageKey') and m.get('matchType')=='EXACT' and 'palarostris' not in n: keys[n]=m['usageKey']
    out[g]={}
    for n,k in keys.items():
        off=0
        while True:
            q=[('taxonKey',k),('basisOfRecord','PRESERVED_SPECIMEN'),('year','1900,2024'),('limit',300),('offset',off)]+[('stateProvince',s) for s in ST]
            r=get(B+'occurrence/search?'+urllib.parse.urlencode(q))
            for x in r['results']:
                out[g][str(x['key'])]={f:x.get(f) for f in('eventDate','stateProvince','institutionCode','recordedBy','locality','county','decimalLatitude','decimalLongitude','species','scientificName','eventTime','catalogNumber')}
            off+=300
            if r['endOfRecords']: break
            time.sleep(.2)
        print('  ',n,k,'count',r['count'],'| merged unique so far',len(out[g]),flush=True)
json.dump(out,open('new3.json','w'))
for g,r in out.items(): print(g,len(r),collections.Counter(x['species'] for x in r.values()).most_common(8))
