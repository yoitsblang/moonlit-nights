import pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, numpy as np, pandas as pd
pa.set_cpu_count(3)
f=pq.ParquetFile('F:/MoonLife/world/inat_squamata.parquet')
cols=['gbifid','genus','species','eventdate','decimallatitude','decimallongitude','coordinateuncertaintyinmeters','recordedby','basisofrecord']
out=[];codes={}
cem=[]
for b in f.iter_batches(batch_size=200000,columns=cols):
    t=pa.Table.from_batches([b])
    c=t.filter(pc.equal(t['genus'],'Cemophora'))
    cem.append(c.select(['decimallatitude','decimallongitude']).to_pandas())
    m=pc.and_(pc.and_(pc.greater(t['decimallatitude'],24),pc.less(t['decimallatitude'],41.5)),pc.and_(pc.greater(t['decimallongitude'],-101),pc.less(t['decimallongitude'],-73)))
    t=t.filter(pc.fill_null(m,False))
    if not t.num_rows: continue
    obs=t['recordedby'].to_pylist()
    oc=[]
    for o in obs:
        if not o: oc.append(-1); continue
        k=str(o[0]['array_element']).strip().lower()
        oc.append(codes.setdefault(k,len(codes)))
    d=t.drop(['recordedby']).to_pandas()
    d['eventdate']=d['eventdate'].dt.tz_localize(None) if d['eventdate'].dt.tz is not None else d['eventdate']
    d['obs']=oc
    out.append(d)
d=pd.concat(out,ignore_index=True)
c=pd.concat(cem); print('Cemophora all',len(c)); print(c.describe())
print(len(d), d.basisofrecord.value_counts().to_dict(), 'observers',len(codes),'nullobs',(d.obs<0).sum())
print('dup ids',d.gbifid.duplicated().sum(),'null dates',d.eventdate.isna().sum())
d.to_pickle('east.pkl')
d['h']=d.eventdate.dt.hour; d['sec']=d.eventdate.dt.hour*3600+d.eventdate.dt.minute*60+d.eventdate.dt.second
print(d.sec.value_counts().head(15))
for g in ['Aspidoscelis','Sceloporus','Cemophora','Hemidactylus','Agkistrodon']:
    x=d[(d.genus==g)&(d.sec>0)]; print(g,len(x),np.bincount(x.h,minlength=24).tolist())
print('years',d[d.genus=='Cemophora'].eventdate.dt.year.value_counts().sort_index().to_dict())
