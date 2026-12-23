"""Middle of each region from the specimens' own coordinates, from files spread over the list -> pos.json"""
import json,time,numpy as np,pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq,pyarrow.fs as fs,concurrent.futures as cf
S=fs.S3FileSystem(anonymous=True,region='us-east-1',request_timeout=60,connect_timeout=20); F=[l.split('\t') for l in open('files.txt')]; F=[k for k,z in F if int(z)>2000][::9]
def one(k):
    try:
        with S.open_input_file('gbif-open-data-us-east-1/'+k) as h: T=pq.ParquetFile(h,pre_buffer=True).read(columns=['countrycode','stateprovince','decimallatitude','decimallongitude','basisofrecord','kingdom'],use_threads=False)
    except Exception: return None
    T=T.filter(pc.and_(pc.and_(pc.equal(T['basisofrecord'],'PRESERVED_SPECIMEN'),pc.is_valid(T['decimallatitude'])),pc.equal(pc.fill_null(T['kingdom'],''),'Animalia')))
    if not T.num_rows: return None
    big=pc.is_in(T['countrycode'],pa.array(['US','MX','AU','BR','CA','CN','IN','RU','AR','ZA'])); reg=pc.binary_join_element_wise(pc.fill_null(T['countrycode'],''),pc.if_else(big,pc.fill_null(T['stateprovince'],''),''),'|')
    t=pa.table({'r':reg,'la':pc.round(T['decimallatitude'],0),'lo':pc.round(T['decimallongitude'],0)}).group_by(['r','la','lo'],use_threads=False).aggregate([([],'count_all')]); return t
t=time.time()
with cf.ThreadPoolExecutor(6) as p: R=[r for r in p.map(one,F) if r is not None]
D={}
for x in pa.concat_tables(R).to_pylist(): D.setdefault(x['r'],[]).append((x['la'],x['lo'],x['count_all']))
def med(v,i): v=sorted(v,key=lambda a:a[i]); c=np.cumsum([a[2] for a in v]); return v[int(np.searchsorted(c,c[-1]/2))][i]
json.dump({r:(med(v,0),med(v,1),sum(a[2] for a in v)) for r,v in D.items()},open('pos.json','w')); print(len(D),'regions','%.0f s'%(time.time()-t))
