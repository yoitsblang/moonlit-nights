"""iNaturalist research-grade sightings with clock time, through GBIF. usage: gbif_time.py NAME... -> times/<name>.csv"""
import sys; A_=sys.argv[1:]; sys.argv=['x']; import gbif_get as g,urllib.parse,csv,os,concurrent.futures as cf
os.makedirs('times',exist_ok=True); INAT='50c9509d-22c7-4a22-a47d-8c48425ef4a7'
def page(a):
    k,off,y=a; d=g.J('https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode({'taxonKey':k,'datasetKey':INAT,'year':y,'limit':300,'offset':off})); return d
def name(t):
    f=f'times/{t}.csv'
    if os.path.exists(f): return
    k=g.J('https://api.gbif.org/v1/species/match?'+urllib.parse.urlencode({'name':t,'kingdom':'Animalia'}))['usageKey']; R=[]
    d0=page((k,0,'2008,2026')); n=d0['count']; D=[d0]
    with cf.ThreadPoolExecutor(3) as p: D+=list(p.map(page,[(k,o,'2008,2026') for o in range(300,min(n,99900),300)]))
    for d in D:
        for x in d['results']: R.append((x['key'],x.get('eventDate',''),x.get('decimalLatitude'),x.get('decimalLongitude'),x.get('coordinateUncertaintyInMeters'),(x.get('recordedBy') or '')[:0],x.get('eventTime') or ''))
    w=csv.writer(open(f,'w',newline='')); w.writerow(['key','date','lat','lon','unc','x','time']); w.writerows(R); print(t,n,len(R),R[0][1:4],R[0][6],flush=True)
if __name__=='__main__':
    for t in A_: name(t)
    print('DONE')
