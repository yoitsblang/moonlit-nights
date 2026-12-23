import sys,json,collections; sys.argv=['x']; from forward import *; from math import log,erf,sqrt
D=json.load(open('F:/MoonLife/diet/diet.json',encoding='utf8')); n=len(D['predator'])
import subprocess,os
if not os.path.exists('inatnames.json'): subprocess.run(['C:/AI/venvs/predict/Scripts/python.exe','-c',"import pyarrow.parquet as pq,json; T=pq.read_table('F:/MoonLife/world/inat_squamata.parquet',columns=['species','genus']).group_by(['species','genus']).aggregate([]).to_pylist(); json.dump([(x['species'],x['genus']) for x in T if x['species']],open('F:/MoonLife/world/inatnames.json','w'))"],check=True)
NM=dict(json.load(open('inatnames.json'))); ep=collections.defaultdict(set); stem=lambda e: e[:-2] if e[-2:] in ('us','um','is') else e[:-1] if e[-1:] in 'ae' else e
SG={x.split(';')[1] for x in D['predator_taxon'] if x and x.count(';')>5}
for s,q in NM.items():
  if len(s.split())>1: ep[stem(s.split()[1])].add(q)
def genus(s):
    p=s.split()
    if len(p)<2: return p[0] if p else None
    if s in NM: return NM[s]
    c=ep.get(stem(p[1]),set()); return p[0] if p[0] in c or not c else (next(iter(c)) if len(c)==1 else p[0])
DAY=set('Dactyloidae Phrynosomatidae Teiidae Lacertidae Agamidae Scincidae Iguanidae Tropiduridae Liolaemidae Leiosauridae Corytophanidae Crotaphytidae Chamaeleonidae Cordylidae Gerrhosauridae Varanidae Gymnophthalmidae Polychrotidae Leiocephalidae Opluridae'.split())
M=collections.defaultdict(lambda:[0,0,0])
print('prey ages',collections.Counter(D['prey_age']).most_common(8))
for i in range(n):
    s,t=D['predator'][i],D['prey_taxon'][i] or ''
    if not s or not t: continue
    q=genus(s); c=max(1,int(D['prey_count'][i] or 1)) if False else 1; f=set(t.split(';')); egg='Squamata' in f and 'egg' in (D['prey_age'][i] or ''); m=M[q]; m[0]+=c; m[1]+=c*egg; m[2]+=c*(egg or bool(f&DAY))
print(len(M),'snake genera with meals; egg shares of the known specialists:',{k:M.get(k) for k in ('Phyllorhynchus','Cemophora','Brachyurophis','Oligodon','Prosymna','Stegonotus')})
def lr(x):
    r=test(x,boot=500); return log(r[0]),(log(r[2])-log(r[1]))/3.92,r
DISC=('Phyllorhynchus','Cemophora','Brachyurophis'); num=den=0; c=collections.Counter(g[P['lit']|P['dark']])
print('TEST 1')
for x in ('Oligodon','Prosymna','Stegonotus'):
    try: b,se,r=lr(x); print('  %-12s %.2f (%.2f-%.2f) %d lit %d dark'%(x,*r[:3],r[4],r[5])); num+=b/se**2; den+=1/se**2
    except Exception as e: print('  ',x,c[x],'cannot be computed',e)
b,se=num/den,den**-.5; print('  pooled %.2f (%.2f-%.2f) one-sided p %.4f'%(np.exp(b),np.exp(b-1.96*se),np.exp(b+1.96*se),.5*(1+erf(b/se/sqrt(2))) if True else 0))
R={}
for x,m in M.items():
    if m[0]>=10 and c[x]>=50:
        try:
            b,se,r=lr(x)
            if np.isfinite(b) and np.isfinite(se) and se>0: R[x]=(b,se,m[1]/m[0],m[2]/m[0],m[0],r)
        except Exception as e: print('skip',x,e)
json.dump({k:v[:5]+(list(map(float,v[5])),) for k,v in R.items()},open('eggs.json','w'))
rng=np.random.default_rng(1)
def slope(K,j):
    y=np.array([R[k][0] for k in K]); w=1/(np.array([R[k][1] for k in K])**2+.02); x=np.array([R[k][j] for k in K]); f=lambda x: ((w*(x-(w*x).sum()/w.sum())*(y-(w*y).sum()/w.sum())).sum()/(w*(x-(w*x).sum()/w.sum())**2).sum()); s=f(x); z=np.array([f(rng.permutation(x)) for _ in range(10000)]); return s,(z<=s).mean()
for nm,K in (('without the discovery genera',[k for k in R if k not in DISC]),('all',list(R))):
    print(nm,len(K),'genera: TEST 2 eggs slope %.2f p %.4f'%slope(K,2),'| TEST 3 eggs and day lizards slope %.2f p %.4f'%slope(K,3))
for k,v in sorted(R.items(),key=lambda a:a[1][0]): print('   %-16s %.2f (%.2f-%.2f) meals %d eggs %.2f eggs+day lizards %.2f'%(k,*v[5][:3],v[4],v[2],v[3]))
