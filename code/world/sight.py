"""All iNaturalist snakes and lizards of the public copy with their clock time -> F:/MoonLife/world/inat_squamata.parquet"""
import os,glob,time,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc,pyarrow.fs as fs,concurrent.futures as cf
S=fs.S3FileSystem(anonymous=True,region='us-east-1',request_timeout=60,connect_timeout=20); INAT='50c9509d-22c7-4a22-a47d-8c48425ef4a7'
F=[l.split('\t') for l in open('files.txt')]; F=[k for k,z in F if int(z)>2000]; B=[F[a:a+60] for a in range(0,len(F),60)]; use=[]
for f in glob.glob('lost/*.parquet'):
    if os.path.getsize(f) and pc.any(pc.equal(pq.read_table(f,columns=['kind'])['kind'],'inat')).as_py(): use+=B[int(os.path.basename(f).split('.')[0])]
C=['gbifid','genus','species','eventdate','decimallatitude','decimallongitude','coordinateuncertaintyinmeters','recordedby','basisofrecord','order','class','datasetkey']
def one(k):
    for t in range(4):
        try:
            with S.open_input_file('gbif-open-data-us-east-1/'+k) as h:
                p=pq.ParquetFile(h,pre_buffer=True); T=p.read(columns=['datasetkey','order','class'],use_threads=False); m=pc.and_(pc.equal(T['datasetkey'],INAT),pc.or_(pc.equal(pc.fill_null(T['order'],''),'Squamata'),pc.equal(pc.fill_null(T['class'],''),'Squamata')))
                if not pc.any(m).as_py(): return None
                return p.read(columns=C,use_threads=False).filter(m).drop(['datasetkey','order','class'])
        except Exception as e: err=e; time.sleep(3)
    print('failed',k,err,flush=True)
t=time.time()
with cf.ThreadPoolExecutor(8) as p: X=[x for x in p.map(one,use) if x is not None]
T=pa.concat_tables(X,promote_options='permissive'); pq.write_table(T,'F:/MoonLife/world/inat_squamata.parquet',compression='zstd'); print(T.num_rows,'rows from',len(X),'files','%.0f s'%(time.time()-t)); print(T.slice(0,3).to_pylist())
