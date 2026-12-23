from core import *
import sys
rng=np.random.default_rng(7)
A,I,E=moongrid(); cls=classes(A,I)
print('== period scan: harmonic (cos,sin) fit robust chi2 (2df), effort-adjusted; true=29.5306')
Ps=np.r_[[27.32,28,30.5,31,33,14.765],np.linspace(20,45,151)]
Ps=np.r_[29.530588,Ps[np.abs(Ps-29.53)>0.35]]
fk={}
for nm,sp in G.items():
    s,d,st,y,o,_=stack(sp); j=jd_evening(ORD,-108.)
    res=[]
    for P in Ps:
        w=2*np.pi*(j[d]-2451550.1)/P
        X=design(None,o,d,True,[np.cos(w),np.sin(w)]); 
        clu=np.floor((j[d]-2451550.1)/P)
        b,V,H=condfit(X,y,st,clu); res.append((b[:2]@np.linalg.solve(V[:2,:2],b[:2]),np.hypot(b[0],b[1])))
    res=np.array(res); f=res[7:]; 
    print(f"{nm:18s} TRUE chi2 {res[0,0]:.1f} amp {res[0,1]:.3f} | "+' '.join(f"{P:.2f}d:{r[0]:.1f}/{r[1]:.3f}" for P,r in zip(Ps[1:7],res[1:7]))+f" | {len(f)} fake periods: median chi2 {np.median(f[:,0]):.1f} 95% {np.quantile(f[:,0],.95):.1f} max {f[:,0].max():.1f} at P={Ps[7:][f[:,0].argmax()]:.2f}",flush=True)
print('== fake Moon with true sky geometry, random phase each calendar year (120 draws): empirical spread of ln ratio')
el0=E.mean(0)
def fakegrid(ph): # ph per year -> elongation shift
    a=np.empty_like(A);i=np.empty_like(A);jd=None
    for k in range(len(ST)):
        jd=jd_evening(ORD,LON[k]); T=(jd-2451545.)/36525; el=(E[k]+ph[YR-1900])%360
        a[k]=altaz((sunlon(T)+el)%360,0*el,jd,LAT[k],LON[k]); i[k]=(1-np.cos(el*np.pi/180))/2
    return a,i
sets={nm:stack(sp) for nm,sp in G.items()}; Z={nm:[] for nm in G}
for it in range(120):
    c=classes(*fakegrid(rng.uniform(0,360,125)))
    for nm,(s,d,st,y,o,_) in sets.items():
        X=design(c[s,d],o,d); b,V,H=condfit(X,y,st,LUN[d]); Z[nm].append((b[0],b[0]/V[0,0]**.5))
for nm,z in Z.items():
    z=np.array(z); r=ratio(G[nm],cls); print(f"{nm:18s} real ln ratio {np.log(r[0]):+.3f}  fake mean {z[:,0].mean():+.3f} sd {z[:,0].std():.3f} (formula se {r[1]:.3f}) -> empirical z {(np.log(r[0])-z[:,0].mean())/z[:,0].std():+.1f}; fakes as extreme {np.mean(np.abs(z[:,0])>=abs(np.log(r[0]))):.3f}; sd of fake z {z[:,1].std():.2f}")
