"""World Moon screen on the public GBIF copy. usage: screen2.py LEVEL(genus|sp) GROUP... Rules: ../RULES.md, "World screen"."""
import sys,json,pickle,glob,os,numpy as np,datetime as dt; sys.path[:0]=['F:/MoonLife','F:/MoonLife/world']
import pyarrow.parquet as pq,pyarrow.compute as pc,pyarrow as pa; pa.set_cpu_count(1)
from screen import light,ratio,bh,FAKE,LM,EPO
POS=json.load(open('F:/LostSpecies/pos.json')); LV=sys.argv[1]; MIN=600 if LV=='genus' else 400
H24=np.array([(m-1)*2+(d>15) for m in range(1,13) for d in range(1,32)]).reshape(12,31)
def load(g):
    f=f'F:/MoonLife/world/sel_{g}.parquet'
    if not os.path.exists(f):
        X=[]
        for p in glob.glob('F:/LostSpecies/moon/*.parquet'):
            t=pq.read_table(p); t=t.filter(pc.equal(pc.fill_null(t['order'],''),g)) if g!='Squamata' else t.filter(pc.or_(pc.equal(pc.fill_null(t['order'],''),g),pc.equal(pc.fill_null(t['class'],''),g))); X.append(t.select(['sp','genus','reg','ymd']))
        t=pa.concat_tables(X).group_by(['sp','genus','reg','ymd']).aggregate([]); pq.write_table(t,f,compression='zstd')
    return pq.read_table(f)
def tables(g):
    t=load(g); t=t.filter(pc.is_valid(t[LV])); t=t.filter(pc.is_in(t['reg'],pa.array([r for r,v in POS.items() if v[2]>=20]))); t=t.select([LV,'reg','ymd']).group_by([LV,'reg','ymd']).aggregate([])
    y=t['ymd'].to_numpy(); u,iv=np.unique(y,return_inverse=True); od=[]
    for v in u:
        try: od.append(dt.date(v//10000,v//100%100,v%100).toordinal())
        except ValueError: od.append(0)
    od=np.array(od)[iv]; G=t[LV].combine_chunks().dictionary_encode(); R=t['reg'].combine_chunks().dictionary_encode(); gn=np.array(G.dictionary.to_pylist()); rn=R.dictionary.to_pylist(); gi=G.indices.to_numpy(); ri=R.indices.to_numpy(); hh=H24[(y//100%100-1).clip(0,11),(y%100-1).clip(0,30)]; ok=(od>0)
    od,gi,ri,hh=od[ok],gi[ok],ri[ok],hh[ok]; N=np.bincount(gi,minlength=len(gn)); keep=N>=MIN; o={}; REG=[]
    for r in range(len(rn)):
        q=ri==r
        if q.sum()<100: continue
        o1,g1,h1=od[q],gi[q],hh[q]; U,i=np.unique(o1,return_index=True); h=h1[i]; n=np.bincount(h,minlength=24); j=len(REG); REG.append((U,rn[r])); s=np.argsort(g1,kind='stable'); gg,st=np.unique(g1[s],return_index=True)
        for k,a,b in zip(gg,st,list(st[1:])+[len(s)]):
            if not keep[k] or b-a<20 or b-a>.9*len(U): continue
            x=np.zeros(len(U)); x[np.searchsorted(U,o1[s[a:b]])]=1; p=(np.bincount(h,x,24)/np.maximum(n,1))[h]; o.setdefault(k,[]).append((x,p,j))
    return gn,o,REG
def moon(o,REG,P=None):
    L=[light(U,*POS[r][:2],P) for U,r in REG]; return {k:[np.concatenate([z[0] for z in v]),np.concatenate([z[1] for z in v]),np.concatenate([L[z[2]][0] for z in v]),np.concatenate([L[z[2]][1] for z in v])] for k,v in o.items()}
def two(T):
    A={k:ratio(t,0) for k,t in T.items()}; A={k:v for k,v in A.items() if v}; cut=bh(np.array([v[4] for v in A.values()])) if A else -1; S=[k for k,v in A.items() if v[4]<=cut]; F=[]
    for k in S:
        b=ratio(T[k],1)
        if b and b[4]<.01 and (b[0]<1)==(A[k][0]<1): F.append((k,A[k],b))
    return len(A),S,F
if __name__=='__main__':
    for g in sys.argv[2:]:
        gn,o,REG=tables(g); T=moon(o,REG); n,S,F=two(T); allr={gn[k]:ratio(t) for k,t in T.items()}; v=np.array([r[3] for r in allr.values() if r]); print(f'== {g} ({LV}): {len(REG)} regions, {n} tested, step 1 picks {len(S)}, step 2 confirms {len(F)}; spread of z {v.std():.2f}',flush=True)
        for k,a,b in sorted(F,key=lambda f:allr[gn[f[0]]][0]): w=allr[gn[k]]; print('  %-22s all %.2f (%.2f-%.2f) z %.1f | halves %.2f z %.1f, %.2f z %.1f | %d lit %d dark'%(gn[k],*w[:4],a[0],a[3],b[0],b[3],w[5],w[6]),flush=True)
        fk={}
        for P in FAKE: m=two(moon(o,REG,P)); fk[P]=(len(m[1]),[gn[k] for k,_,_ in m[2]])
        print('  made-up Moons, picks and confirmations:',fk,flush=True); pickle.dump(allr,open(f'F:/MoonLife/world/r2_{LV}_{g}.pkl','wb'))
