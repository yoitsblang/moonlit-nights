import json,re
from core import *
J=json.load(open('inst.json')); 
a,i,e=moon(jd_evening(ORD,-108.),32.5,-108.); c1=classes(a[None],i[None])[0]
def fit(items):
    R=[]
    for q,arr in enumerate(items):
        y=(arr>0)*1.; ok=np.isin(MO,range(3,11)); st=(YR-1900)*12+MO; has=np.bincount(st,y*ok,2000)>0; m=ok&has[st]
        d=np.nonzero(m)[0]; R.append((d,st[d]+q*10**5,y[d]))
    d,st,y=[np.concatenate(t) for t in zip(*R)]
    X=design(c1[d],None,d,False); b,V,H=condfit(X,y,st,LUN[d]); return f"{np.exp(b[0]):.2f}(z{b[0]/V[0,0]**.5:+.1f},n{y.sum():.0f})",np.exp(b[0])
arrs={}
for k,r in J.items():
    x=np.zeros(N)
    for t,v in r.items():
        if re.fullmatch(r'\d{4}-\d\d-\d\d',t):
            o=dt.date.fromisoformat(t).toordinal()-O0
            if 0<=o<N: x[o]+=v
    arrs[tuple(k.split('|'))]=x
for nm in('spadefoots','night snakes'):
    I=sorted({k[1] for k in arrs if k[0] in G[nm] and sum((v>0).sum() for q,v in arrs.items() if q[0] in G[nm] and q[1]==k[1])>=60}); print('dropped (<60 dated days):',{k[1] for k in arrs if k[0] in G[nm]}-set(I)); al=[v for k,v in arrs.items() if k[0] in G[nm]]
    r={n:fit([v for k,v in arrs.items() if k[0] in G[nm] and k[1]==n]) for n in I}
    L={n:fit([v for k,v in arrs.items() if k[0] in G[nm] and k[1]!=n])[1] for n in I}
    print(nm,'all listed collections',fit(al)[0]); print('   each:',' '.join(f"{n}:{r[n][0]}" for n in I)); print('   leave-one-collection-out %.2f-%.2f'%(min(L.values()),max(L.values())),'below 1:',sum(v[1]<1 for v in r.values()),'of',len(r))
# size of nights
A,I_,E=moongrid(); cls=classes(A,I_)
print('days with at least k specimens of the group species (ratio)')
import core
for nm in G:
    out=[]
    for k in(1,2,3,5,10):
        sv={t:C[t].copy() for t in G[nm]}
        for t in G[nm]: core.C[t]=np.where(sv[t]>=k,sv[t],0)
        r=ratio(G[nm],cls,effort=False); out.append(f">={k}: {r[0]:.2f}(z{r[2]:+.1f},n{r[3]+r[4]:.0f})")
        for t in G[nm]: core.C[t]=sv[t]
    print(' ',nm,' '.join(out))
# are bigger catches/lags: date errors: move a random share of dates back a day (specimen really taken the evening before)
rng=np.random.default_rng(1)
print('date error: if share f of specimens is dated the morning after, corrected ratio')
for nm in('spadefoots','night snakes'):
    out=[]
    for f in(0,.25,.5,1):
        sv={t:C[t].copy() for t in G[nm]}
        for t in G[nm]:
            mv=(rng.random(sv[t].shape)<f)*sv[t]; core.C[t]=sv[t]-mv+np.roll(mv,-1,axis=1)
        r=ratio(G[nm],cls,effort=False); out.append(f"{f}: {r[0]:.2f}(z{r[2]:+.1f})")
        for t in G[nm]: core.C[t]=sv[t]
    print(' ',nm,' '.join(out))
