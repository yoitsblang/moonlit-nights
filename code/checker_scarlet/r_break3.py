from r_core import *
from r_eph import state
import time; t0=time.time()
e=classify(d); C=cem&dk
# --- A: own-night test (no comparison species): same place & clock time on the 29 nights each side
def own(mask):
    i=np.where(mask&(e!=0))[0]; ks=np.arange(-29,30); ks=ks[ks!=0]
    j=(d.jd.values[i][:,None]+ks[None,:]).ravel(); la=np.repeat(d.decimallatitude.values[i],len(ks)); lo=np.repeat(d.decimallongitude.values[i],len(ks))
    sa,ma,ill,ph,lux=state(j,la,lo)
    b=((ill>=.5)&(ma>=10)).reshape(len(i),-1).sum(1); k=(ma<0).reshape(len(i),-1).sum(1)
    return e[i],d.li.values[i],b,k
def ownor(x,l,b,k,w=None):
    n=b+k; wc=1 if w is None else w[l]
    num=(wc*(x==1)*k/n).sum(); den=(wc*(x==-1)*b/n).sum(); return num/den
def ownrun(name,mask,nb=600):
    q=own(mask); o=ownor(*q); r=np.random.default_rng(3)
    bs=np.log([ownor(*q,r.multinomial(NL,np.ones(NL)/NL)) for _ in range(nb)]); bs=bs[np.isfinite(bs)]
    return o,np.exp(np.percentile(bs,[2.5,97.5])),np.log(o)/bs.std(),len(q[0])
print('--- own-night test, each genus alone; and MH genus vs all others; sun<-12')
gc=d.genus[dk].value_counts(); gs=[g for g in gc.index if gc[g]>=150]
rows=[]
for g in gs:
    m=(d.genus==g).values&dk
    if gc[g]>2500: # thin cases for speed
        ix=np.where(m)[0]; r=np.random.default_rng(5); m2=np.zeros(len(d),bool); m2[r.choice(ix,2500,replace=False)]=True
    else: m2=m
    a=ownrun(g,m2); o=run(g,m2,(d.genus!=g).values&dk,e,nb=300,show=False)
    rows.append((g,gc[g],a,o)); print(f'{g:15s} n={gc[g]:5d} own-night OR {a[0]:.2f} [{a[1][0]:.2f},{a[1][1]:.2f}] z={a[2]:+.1f} | vs others OR {o[0]:.2f} [{o[1]:.2f},{o[2]:.2f}] z={o[3]:+.1f}',flush=True)
z=np.array([r[3][3] for r in rows if r[0]!='Cemophora']); print('other genera: n',len(z),'z sd %.2f'%z.std(),'min %.1f max %.1f'%(z.min(),z.max()),'share |z|>2: %.2f'%(np.abs(z)>2).mean())
lo_=np.log([r[3][0] for r in rows if r[0]!='Cemophora']); print('other genera logOR sd %.2f, lowest OR %.2f'%(lo_.std(),np.exp(lo_.min())),'Cem logOR',round(np.log([r[3][0] for r in rows if r[0]=='Cemophora'][0]),2))
print('t',time.time()-t0)
