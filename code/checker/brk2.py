from core import *
A,I,E=moongrid(); cls=classes(A,I)
_r=ratio
def ratio(*a,**k):
    try: return _r(*a,**k)
    except ValueError: return (np.nan,)*3+(0,0)
f=lambda r:f"{r[0]:.2f}(z{r[2]:+.1f},n{r[3]+r[4]:.0f})"
def show(nm,sp,items):
    print(f"{nm:18s}",'  '.join(f"{k}:{f(ratio(sp,cls,**kw))}" for k,kw in items),flush=True)
P=lambda ts:sum(C[t] for t in ts)>0
frog=P(['Anura']); toads=P(G['other toads/frogs']); cot=P(G['rattlesnakes']); gek=P(['Coleonyx variegatus']); side=P(['Crotalus cerastes']); ns=P(G['night snakes']); day=P(G['day snakes'])
print('== only state-days with proof someone collected (a) toads/frogs (b) rattlesnake (c) gecko (d) sidewinder (e) day snake (f) night snakes')
for nm,sp in G.items():
    it=[]
    for k,m,own in(('toad',toads,'other toads/frogs'),('rattler',cot,'rattlesnakes'),('gecko',gek,''),('sidewinder',side,'rattlesnakes'),('daysnake',day,'day snakes'),('nightsnake',ns,'night snakes')):
        if own!=nm: it.append((k,dict(mask=m)))
    show(nm,sp,it)
print('== extra night-active controls'); 
for t in ['Coleonyx variegatus','Lampropeltis getula','Leptotyphlopidae','Tantilla','Elapidae','Crotalus viridis','Spea hammondii','Spea intermontana']:
    print(f"{t:22s} effort {f(ratio([t],cls))}  none {f(ratio([t],cls,effort=False))}")
print('== leave one state out / each state')
big=[ST.index(x) for x in('Arizona','California','New Mexico','Texas','Nevada','Kansas','Oklahoma')]; oth=[i for i in range(len(ST)) if i not in big]
for nm in G:
    show(nm,G[nm],[(ST[i][:6],dict(states=[i])) for i in big]+[('rest',dict(states=oth))])
    v=[ratio(G[nm],cls,states=[j for j in range(len(ST)) if j!=i])[0] for i in range(len(ST))]; print(f"{'':18s} leave-one-state-out {min(v):.2f}-{max(v):.2f}")
print('== eras')
for nm in G:
    show(nm,G[nm],[(f"{a}-{b}",dict(mask=((YR>=a)&(YR<=b))[None,:])) for a,b in((1900,1939),(1940,1954),(1955,1964),(1965,1974),(1975,1989),(1990,2024))])
print('== months')
for nm in G:
    show(nm,G[nm],[(k,dict(months=m)) for k,m in(('Mar-Apr',[3,4]),('May',[5]),('Jun',[6]),('Jul',[7]),('Aug',[8]),('Sep-Oct',[9,10]))])
