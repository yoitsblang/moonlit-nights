"""Each observer against themself: strata = observer x 3-month season, others = every other reptile that person found after dark"""
import sys,os,subprocess,json; sys.argv=['x']; from forward import *; import forward as F
if not os.path.exists('who.npz'): subprocess.run(['C:/AI/venvs/predict/Scripts/python.exe','-c',"import pyarrow.parquet as pq,pyarrow.compute as pc,numpy as np,pyarrow as pa; T=pq.read_table('F:/MoonLife/world/inat_squamata.parquet',columns=['gbifid','recordedby']); L=T['recordedby'].combine_chunks(); w=[(x[0]['array_element'] if x else '') for x in L.to_pylist()]; c=pa.array(w).dictionary_encode().indices.to_numpy(); np.savez('F:/MoonLife/world/who.npz',id=np.array(T['gbifid'].to_pylist(),dtype='U12'),w=c)"],check=True)
W=np.load('who.npz'); s=np.argsort(W['id']); w=W['w'][s][np.searchsorted(W['id'][s],D['id'][k])]
Q=dict(P); Q['st']=w.astype(np.int64)*10+(mo-1)//3
for x in ('Cemophora','Furina','Brachyurophis','Lampropeltis','Trimorphodon','Phyllorhynchus','Arizona','Hypsiglena','Rhinocheilus'):
    A=g==x; q=np.isin(Q['st'],np.unique(Q['st'][A])); r=mh({a:b[A] for a,b in Q.items()},{a:b[~A&q] for a,b in Q.items()},boot=1000); print('%-15s each person against themself %.2f (%.2f-%.2f) p %.4f | %d lit %d dark | %d people'%(x,*r[:6],len(np.unique(w[A]))),flush=True)
