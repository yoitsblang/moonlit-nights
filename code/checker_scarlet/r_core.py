import numpy as np, pandas as pd
d=pd.read_pickle('dark.pkl').reset_index(drop=True)
LIZ=set('Hemidactylus Anolis Plestiodon Sceloporus Iguana Ophisaurus Scincella Agama Gekko Leiocephalus Basiliscus Aspidoscelis Sphaerodactylus Phelsuma Tarentola Ctenosaura Ameiva Pholidoscelis Trachylepis Varanus Tupinambis Salvator Rhineura Phrynosoma Crotaphytus Holbrookia Urosaurus Cophosaurus Coleonyx Gonatodes Cnemidophorus Chamaeleo Furcifer Calotes Lepidodactylus Eutropis Mabuya Cosymbotus Pogona Eublepharis Norops Cyclura Uta Cyrtopodion Mediodactylus Sphenomorphus Chalcides Podarcis Lacerta Neoseps Eumeces Anguis Trioceros Draco Teratoscincus'.split())
d['snake']=~d.genus.isin(LIZ)&d.genus.notna()
L0=d.lun.min(); d['li']=d.lun-L0; NL=int(d.li.max()+1)
def classify(d,illmin=0.5,altmin=10,down=0):
    e=np.zeros(len(d),int)
    e[(d.ill.values>=illmin)&(d.moon.values>=altmin)]=1
    e[d.moon.values<down]=-1
    return e
def sets(case,ctrl,e,km=150,dd=20,hh=1.0,yy=99,sameobs=False,samemon=False,extra=None):
    """returns per case arrays: exposure, lun, B[i,L],K[i,L]"""
    ci=np.where(case&(e!=0))[0]; ki=np.where(ctrl&(e!=0))[0]
    A={c:d[c].values for c in('decimallatitude','decimallongitude','doy','lmt','yr','obs','li','night')}
    B=np.zeros((len(ci),NL),np.float32);K=B.copy()
    kl=A['li'][ki];ke=e[ki]
    for n,i in enumerate(ci):
        dy=(A['decimallatitude'][ki]-A['decimallatitude'][i])*111.2
        dx=(A['decimallongitude'][ki]-A['decimallongitude'][i])*111.2*np.cos(np.radians(A['decimallatitude'][i]))
        q=np.abs(A['doy'][ki]-A['doy'][i]);q=np.minimum(q,365-q)
        h=np.abs(A['lmt'][ki]-A['lmt'][i]);h=np.minimum(h,24-h)
        m=(dx*dx+dy*dy<km*km)&(q<=dd)&(h<=hh)&(np.abs(A['yr'][ki]-A['yr'][i])<=yy)
        if sameobs: m&=A['obs'][ki]==A['obs'][i]
        if samemon: m&=kl==A['li'][i]
        if extra is not None: m&=extra(i,ki)
        B[n]=np.bincount(kl[m&(ke==1)],minlength=NL); K[n]=np.bincount(kl[m&(ke==-1)],minlength=NL)
    return ci,e[ci],A['li'][ci],B,K
def mh(x,l,B,K,w=None):
    if w is None: b=B.sum(1);k=K.sum(1);wc=np.ones(len(x))
    else: b=B@w;k=K@w;wc=w[l]
    n=b+k; ok=n>0
    nn=np.where(ok,n,1)
    num=(wc*(x==1)*k/nn)[ok].sum(); den=(wc*(x==-1)*b/nn)[ok].sum()
    exp=(wc*b/nn)[ok].sum(); obs=(wc*(x==1))[ok].sum()
    return num/den if den>0 else np.nan, obs, exp, int(ok.sum())
def run(name,case,ctrl,e,nb=1000,seed=1,show=True,**kw):
    ci,x,l,B,K=sets(case,ctrl,e,**kw)
    o,ob,ex,n=mh(x,l,B,K); r=np.random.default_rng(seed)
    bs=np.array([mh(x,l,B,K,r.multinomial(NL,np.ones(NL)/NL).astype(np.float32))[0] for _ in range(nb)])
    bs=np.log(bs[(bs>0)&np.isfinite(bs)]); lo,hi=np.exp(np.percentile(bs,[2.5,97.5])); z=np.log(o)/bs.std()
    if show: print(f'{name:46s} OR {o:.2f} [{lo:.2f},{hi:.2f}] z={z:+.1f}  matched n={n} bright obs {ob:.0f} exp {ex:.0f} dark obs {n-ob:.0f}; ctrl/case med {np.median((B+K).sum(1)):.0f}',flush=True)
    return o,lo,hi,z,n,ob,ex
cem=(d.genus=='Cemophora').values; oth=~cem; snk=(d.snake&(d.genus!='Cemophora')).values; dk=(d.sun<-12).values
