"""World Moon screen. usage: screen.py GROUP... -> prints and writes scr_<group>.pkl. Rules: ../RULES.md, "World screen"."""
import sys,pickle,numpy as np,datetime as dt; sys.path.insert(0,'F:/MoonLife')
from moonup import alt,local
from math import erf,sqrt
LM=29.530588; EPO=730125.26   # ordinal of the new Moon of 6 January 2000, 18:14 UT
FAKE=(25.3,27.7,31.7,34.6)
def half(o): d=dt.date.fromordinal(int(o)); return (d.month-1)*2+(d.day>15)
def light(o,lat,lon,P=None):
    """evening Moon at 21:00 local solar time: 1 moonlit, 0 dark, -1 neither; and the lunar month. P: made-up cycle"""
    t=o+(21-lon/15)/24; cyc=np.floor((t-EPO)/(P or LM)).astype(int); u=o.astype(float)
    if P: off=((t-EPO)/P%1-(t-EPO)/LM%1)*LM; off=(off+LM/2)%LM-LM/2; u=u+off
    a,l=alt(local(u,lon,21),lat,lon); return np.where((a>10)&(l>.5),1,np.where(a<0,0,-1)),cyc
def build(g,drop=()):
    D=pickle.load(open(g+'.pkl','rb')); R={}
    for (k,r),d in D['days'].items():
        if D['pos'].get(r) and len(d)>=40: R.setdefault(r,{})[k]=np.array(d)
    return D,{r:v for r,v in R.items() if len(v)>=2}
def table(D,R,P=None,H=None):
    """per genus arrays: x, p, light, cycle, region"""
    o={}
    for r,v in R.items():
        U=np.unique(np.concatenate(list(v.values()))); lat,lon=D['pos'][r]; L,c=light(U,lat,lon,P)
        if H is None or r not in H: h=np.array([half(i) for i in U]); (H is not None) and H.__setitem__(r,h)
        else: h=H[r]
        n=np.bincount(h,minlength=24)
        for k,d in v.items():
            x=np.isin(U,d,assume_unique=True).astype(float); p=(np.bincount(h,x,24)/np.maximum(n,1))[h]; o.setdefault(k,[]).append((x,p,L,c,np.full(len(U),hash(r)%10**9)))
    return {k:[np.concatenate(z) for z in zip(*v)] for k,v in o.items()}
def ratio(T,parity=None):
    x,p,L,c=T[:4]; m=np.ones(len(x),bool) if parity is None else c%2==parity; a=m&(L==1); b=m&(L==0); X,E,Y,F=x[a].sum(),p[a].sum(),x[b].sum(),p[b].sum()
    if min(X,Y)<10: return None
    A,B=X/E,Y/F; z=np.where(a,(x-A*p)/X,0)-np.where(b,(x-B*p)/Y,0); _,i=np.unique(c,return_inverse=True); se=sqrt((np.bincount(i,z)**2).sum()); q=np.log(A/B); return float(A/B),float(np.exp(q-1.96*se)),float(np.exp(q+1.96*se)),float(q/se),1-erf(abs(q/se)/sqrt(2)),int(X),int(Y)
def bh(p,q=.05):
    s=np.sort(p); k=np.nonzero(s<=q*np.arange(1,len(s)+1)/len(s))[0]; return s[k[-1]] if len(k) else -1
def two(T):
    A={k:ratio(t,0) for k,t in T.items()}; A={k:v for k,v in A.items() if v}; cut=bh(np.array([v[4] for v in A.values()])) if A else -1; S=[k for k,v in A.items() if v[4]<=cut]; F=[]
    for k in S:
        b=ratio(T[k],1)
        if b and b[4]<.01 and (b[0]<1)==(A[k][0]<1): F.append((k,A[k],b))
    return len(A),S,F
if __name__=='__main__':
    for g in sys.argv[1:]:
        D,R=build(g); H={}; T=table(D,R,None,H); n,S,F=two(T); print(f'== {g}: {len(R)} regions, {n} genera tested, step 1 picks {len(S)}, step 2 confirms {len(F)}',flush=True)
        for k,a,b in sorted(F,key=lambda f:ratio(T[f[0]])[0]):
            w=ratio(T[k]); print('  %-18s %-18s all %.2f (%.2f-%.2f) z %.1f | half one %.2f z %.1f, half two %.2f z %.1f | %d lit %d dark'%(*D['name'][k][:2],*w[:4],a[0],a[3],b[0],b[3],w[5],w[6]),flush=True)
        print('  made-up Moons confirm:',{P:(len(f[1]),[D['name'][k][0] for k,_,_ in f[2]]) for P in FAKE for f in [two(table(D,R,P,H))]},flush=True)
        pickle.dump({D['name'][k]:ratio(t) for k,t in T.items()},open(f'scr_{g}.pkl','wb'))
