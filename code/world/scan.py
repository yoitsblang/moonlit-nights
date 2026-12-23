"""One pass over the public GBIF copy of 1 December 2026 (Amazon, no account). usage: scan.py PART OF [LIMIT]
Writes per 60 files: moon/<n>.parquet  distinct (species, genus, order, class, region, day) of animal specimens with an exact day, 1900 on
                     lost/<n>.parquet  per species and kind of record: count, first and last year"""
import sys,os,time,pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq,pyarrow.fs as fs,concurrent.futures as cf
pa.set_cpu_count(1); pa.set_io_thread_count(8)
INAT='50c9509d-22c7-4a22-a47d-8c48425ef4a7'; S=fs.S3FileSystem(anonymous=True,region='us-east-1',request_timeout=60,connect_timeout=20)
C=['specieskey','genus','order','class','kingdom','countrycode','stateprovince','year','month','day','basisofrecord','datasetkey','occurrencestatus']
def one(k):
    for t in range(5):
        try:
            with S.open_input_file('gbif-open-data-us-east-1/'+k) as h: T=pq.ParquetFile(h,pre_buffer=True).read(columns=C,use_threads=False)
            break
        except Exception as e:
            err=e; time.sleep(3+5*t)
    else: raise err
    T=T.filter(pc.not_equal(pc.fill_null(T['occurrencestatus'],'PRESENT'),'ABSENT')); b=T['basisofrecord']; sp=pc.is_in(b,pa.array(['PRESERVED_SPECIMEN','MATERIAL_SAMPLE'])); full=pc.and_(pc.is_valid(T['day']),pc.and_(pc.is_valid(T['month']),pc.greater_equal(pc.fill_null(T['year'],0),1900)))
    m=T.filter(pc.and_(pc.and_(sp,full),pc.equal(pc.fill_null(T['kingdom'],''),'Animalia'))); M=None
    if m.num_rows:
        big=pc.is_in(m['countrycode'],pa.array(['US','MX','AU','BR','CA','CN','IN','RU','AR','ZA'])); st=pc.if_else(big,pc.fill_null(m['stateprovince'],''),''); reg=pc.binary_join_element_wise(pc.fill_null(m['countrycode'],''),st,'|')
        d=pc.add(pc.add(pc.multiply(pc.cast(m['year'],pa.int32()),10000),pc.multiply(pc.cast(m['month'],pa.int32()),100)),pc.cast(m['day'],pa.int32())); M=pa.table({'sp':m['specieskey'],'genus':m['genus'],'order':m['order'],'class':m['class'],'reg':reg,'ymd':d}).group_by(['sp','genus','order','class','reg','ymd'],use_threads=False).aggregate([])
    l=T.filter(pc.is_valid(T['specieskey'])); L=None
    if l.num_rows:
        kind=pc.if_else(pc.equal(l['datasetkey'],INAT),'inat',l['basisofrecord']); L=pa.table({'sp':l['specieskey'],'kind':kind,'year':pc.cast(l['year'],pa.int32())}).group_by(['sp','kind'],use_threads=False).aggregate([([],'count_all'),('year','min'),('year','max'),('year','count')])
    return M,L
def merge(X,keys,agg=[],names=None):
    X=[x for x in X if x is not None]
    if not X: return None
    t=pa.concat_tables([x.cast(X[0].schema) if x.schema!=X[0].schema else x for x in X],promote_options='permissive').group_by(keys,use_threads=False).aggregate(agg); return t.rename_columns(names) if names else t
if __name__=='__main__':
    i,n=int(sys.argv[1]),int(sys.argv[2]); F=[l.split('\t') for l in open('files.txt')]; F=[k for k,z in F if int(z)>2000]; B=[F[a:a+60] for a in range(0,len(F),60)]
    if len(sys.argv)>3: B=B[::max(1,len(B)//int(sys.argv[3]))][:int(sys.argv[3])]
    os.makedirs('moon',exist_ok=True); os.makedirs('lost',exist_ok=True); t=time.time()
    for b,fl in enumerate(B):
        if b%n!=i or os.path.exists(f'lost/{b}.parquet'): continue
        with cf.ThreadPoolExecutor(4) as p: R=list(p.map(one,fl))
        M=merge([r[0] for r in R],['sp','genus','order','class','reg','ymd']); L=merge([r[1] for r in R],['sp','kind'],[('count_all','sum'),('year_min','min'),('year_max','max'),('year_count','sum')],['sp','kind','n','y0','y1','ny'])
        if M is not None: pq.write_table(M.sort_by([('sp','ascending'),('ymd','ascending')]),f'moon/{b}.parquet',compression='zstd')
        if L is not None: pq.write_table(L,f'lost/{b}.parquet.tmp',compression='zstd'); os.replace(f'lost/{b}.parquet.tmp',f'lost/{b}.parquet')
        else: open(f'lost/{b}.parquet','w').close()
        print(b,len(B),'moon',M.num_rows if M is not None else 0,'lost',L.num_rows if L is not None else 0,'%.0f s'%(time.time()-t),flush=True)
    print('DONE',i)
