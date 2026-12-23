import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, datetime as dt
from load import load
from moon import *
LL={'Arizona':(32.8,-111.),'Baja California Sur':(25.5,-111.7),'California':(34.,-116.8),'Chihuahua':(28.6,-106.),'Coahuila':(27.,-102.),'Colorado':(38.7,-104.),'Durango':(24.8,-104.5),'Kansas':(38.3,-98.5),'Nebraska':(41.3,-100.),'Nevada':(37.5,-116.),'New Mexico':(33.5,-106.5),'Oklahoma':(35.3,-98.5),'Sinaloa':(24.8,-107.5),'Sonora':(29.5,-110.8),'Tamaulipas':(24.3,-98.6),'Texas':(30.8,-100.5),'Utah':(38.,-112.),'Zacatecas':(23.3,-102.7)}
def ll(s):
    if s in LL: return LL[s]
    if s.startswith('Nuevo'): return (25.3,-100.)
    if s.startswith('San Luis'): return (22.7,-101.)
    raise KeyError(s)
G={'spadefoots':['Scaphiopus couchii','Spea bombifrons','Spea multiplicata'],
 'night snakes':['Hypsiglena','Rhinocheilus lecontei','Arizona elegans'],
 'other toads/frogs':['Anaxyrus cognatus','Anaxyrus debilis','Anaxyrus punctatus','Anaxyrus woodhousii','Anaxyrus speciosus','Incilius alvarius','Gastrophryne olivacea'],
 'day snakes':['Masticophis flagellum','Thamnophis elegans','Pituophis catenifer','Salvadora'],
 'rattlesnakes':['Crotalus atrox','Crotalus scutulatus','Crotalus cerastes']}
SN=['Colubridae','Viperidae','Elapidae','Leptotyphlopidae']; ALL=SN+['Anura']
O0=dt.date(1900,1,1).toordinal(); O1=dt.date(2024,12,31).toordinal(); N=O1-O0+1
raw=load(); ST=sorted({k[1] for k in raw}); si={s:i for i,s in enumerate(ST)}
C={}
for (t,s),(r,_,_) in raw.items():
    a=C.setdefault(t,np.zeros((len(ST),N),np.int32))
    for d,v in r.items():
        o=d.toordinal()-O0
        if 0<=o<N: a[si[s],o]=v
dd=[dt.date.fromordinal(O0+i) for i in range(N)]
YR=np.array([d.year for d in dd]);MO=np.array([d.month for d in dd]);DY=np.array([d.day for d in dd])
ORD=np.arange(N)+O0
LAT=np.array([ll(s)[0] for s in ST]);LON=np.array([ll(s)[1] for s in ST])
TOT=sum(C[a] for a in ALL)
def lunation(shift=0): 
    j=jd_of_ord(ORD)+1.2
    return np.floor((j-2451550.1)/29.530588).astype(int)
LUN=lunation()
def moongrid(hour=21.,dayshift=0,P=None,ph=0.):
    A=np.empty((len(ST),N));I=A.copy();E=A.copy()
    for i in range(len(ST)):
        jd=jd_evening(ORD+dayshift,LON[i],hour)
        A[i],I[i],E[i]=moon(jd,LAT[i],LON[i]) if P is None else fake_moon(jd,LAT[i],LON[i],P,ph)
    return A,I,E
def classes(A,I):
    """0 below horizon, 1 bright&up>10, 2 in between"""
    c=np.full(A.shape,2,np.int8); c[A<=0]=0; c[(I>.5)&(A>=10)]=1; return c
OKDAY=(MO>=3)&(MO<=10)&(DY>0)
def rows(species,groupmembers=None,effort=True,mask=None,resp='pres',states=None,extra=None,months=None):
    """rows: dict of state idx, day idx, stratum, y, effort other"""
    gm=groupmembers or [species]
    oth=np.maximum(TOT-sum(C[g] for g in gm),0)
    ok=OKDAY.copy() if months is None else np.isin(MO,months)
    m=np.broadcast_to(ok,TOT.shape).copy()
    if effort: m&=(TOT>0)
    if mask is not None: m&=mask
    if states is not None:
        z=np.zeros(len(ST),bool);z[states]=1;m&=z[:,None]
    y=C[species]
    y={'pres':lambda y:(y>0)*1.,'count':lambda y:y*1.,'log':lambda y:np.log2(1.+y)}[resp](y)
    s,d=np.nonzero(m)
    st=(s*200+(YR[d]-1900))*12+MO[d]-1
    yy=y[s,d]
    # drop strata with no event
    u,inv=np.unique(st,return_inverse=True)
    keep=np.bincount(inv,yy)[inv]>0
    s,d,st,yy=s[keep],d[keep],st[keep],yy[keep]
    return s,d,st,yy,oth[s,d]
def condfit(X,y,st,clu,it=25):
    """conditional multinomial (fixed-effect Poisson) with stratum effects; cluster-robust cov"""
    u,g=np.unique(st,return_inverse=True); ng=len(u); k=X.shape[1]
    n=np.bincount(g,y,ng); b=np.zeros(k)
    for _ in range(it):
        e=np.exp(np.clip(X@b,-30,30)); S=np.bincount(g,e,ng); p=e/S[g]; mu=p*n[g]
        xb=np.stack([np.bincount(g,p*X[:,j],ng) for j in range(k)],1)
        Xc=X-xb[g]
        sc=X.T@(y-mu); H=(Xc*mu[:,None]).T@Xc
        step=np.linalg.pinv(H)@sc; b=b+np.clip(step,-2,2)
        if np.abs(step).max()<1e-7: break
    cu,ci=np.unique(clu,return_inverse=True)
    r=(Xc*(y-mu)[:,None]); U=np.stack([np.bincount(ci,r[:,j],len(cu)) for j in range(k)],1)
    Hi=np.linalg.pinv(H); V=Hi@(U.T@U)@Hi*len(cu)/(len(cu)-1)
    return b,V,Hi
def design(cl,oth,d,effort=True,mooncols=None):
    c=[]
    if mooncols is None: c+=[(cl==1)*1.,(cl==2)*1.]
    else: c+=mooncols
    x=(DY[d]-15.5)/15
    ph=2*np.pi*(DY[d])/30.
    # within-month season drift differing by month (linear), 8 months
    for m in range(3,11): c.append(x*(MO[d]==m))
    if effort: c+= [np.log1p(oth),(oth==0)*1.]
    X=np.stack(c,1); return X[:,X.std(0)>0]
def stack(sp,effort=True,gm=None,**kw):
    out=[]
    for i,t in enumerate(sp):
        r=rows(t,gm or sp,effort,**kw); s,d,st,y,o=r
        out.append((s,d,st+i*10**6,y,o,np.full(len(s),i)))
    return [np.concatenate(q) for q in zip(*out)]
def ratio(sp,cls,effort=True,gm=None,**kw):
    s,d,st,y,o,_=stack(sp,effort,gm,**kw)
    X=design(cls[s,d],o,d,effort)
    b,V,H=condfit(X,y,st,LUN[d]); c=cls[s,d]
    return np.exp(b[0]),np.sqrt(V[0,0]),b[0]/np.sqrt(V[0,0]),y[c==1].sum(),y[c==0].sum()
