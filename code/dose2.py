"""Dose, eras and calendar count, museum records. writes dose2.json"""
import gbif_test as gt, gbif_eve as ge, numpy as np, json, datetime as dt, sys
from moonup import *
C=dict(ge.C); C.update({'California':(35,-117.5),'Nevada':(38,-116.5)}); ST0=list(gt.ST); frog={s:gt.days('Anura',s) for s in ST0}
def merge(L,s):
    o={}
    for t in L: o.update(gt.days(t,s))
    return o
def merge0(L,s):
    o={}
    for t in L: o.update(gt.days(t,s))
    return o
sn={s:merge(['Colubridae','Viperidae','Elapidae','Leptotyphlopidae'],s) for s in C}
D0=gt.days
ge.days=lambda t,s: merge0(['Chionactis','Sonora occipitalis','Sonora annulata'],s) if t=='SHOVEL' else D0(t,s)
G={'new night snakes':(['Phyllorhynchus','SHOVEL','Trimorphodon'],sn),'all six night snakes':(['Hypsiglena','Rhinocheilus lecontei','Arizona elegans','Phyllorhynchus','SHOVEL','Trimorphodon'],sn),'night snakes':(['Hypsiglena','Rhinocheilus lecontei','Arizona elegans'],sn),'spadefoots':(['Scaphiopus couchii','Spea bombifrons','Spea multiplicata'],frog),'other toads and frogs':(['Anaxyrus cognatus','Anaxyrus debilis','Incilius alvarius','Anaxyrus punctatus','Anaxyrus woodhousii','Anaxyrus speciosus','Gastrophryne olivacea'],frog),'day snakes':(['Masticophis flagellum','Thamnophis elegans','Pituophis catenifer','Salvadora'],sn)}
B=[-1,0,.1,.3,.5,.7,1.01]; out={}
for g,(L,A) in G.items():
    ge.A=A; ge.ST=list(A); ge.C=C; P=[ge.rows(t) for t in L]; R=np.concatenate(P); o,x,p,e,m,lit=R.T; light=np.where(e>0,lit*np.sin(np.radians(np.clip(e,0,90))),-.5); cy=np.floor((o+.458-gt.EPO)/gt.LM).astype(int); u,iv=np.unique(cy,return_inverse=True); r=np.random.default_rng(5); W=r.multinomial(len(u),np.ones(len(u))/len(u),1000)
    q=[]
    for a,b in zip(B[:-1],B[1:]):
        k=(light>=a)&(light<b); X=np.bincount(iv,x*k,len(u)); E=np.bincount(iv,p*k,len(u)); z=(W@X)/(W@E); q.append((float(X.sum()/E.sum()),float(np.percentile(z,2.5)),float(np.percentile(z,97.5)),int(X.sum())))
    ev=(e>10)&(lit>.5); dk=e<0; rt=lambda k:(x[k&ev].sum()/p[k&ev].sum())/(x[k&dk].sum()/p[k&dk].sum()); yr=np.array([dt.date.fromordinal(int(i)).year for i in o]); er={n:round(float(rt(k)),2) for n,k in (('1900-1949',yr<1950),('1950-1969',(yr>=1950)&(yr<1970)),('1970-1989',(yr>=1970)&(yr<1990)),('1990-2025',yr>=1990))}
    X=np.bincount(iv,x*ev,len(u)),np.bincount(iv,p*ev,len(u)),np.bincount(iv,x*dk,len(u)),np.bincount(iv,p*dk,len(u)); z=(W@X[0])/(W@X[1])/((W@X[2])/(W@X[3])); out[g]=dict(dose=q,ratio=[float(rt(ev|dk)),float(np.percentile(z,2.5)),float(np.percentile(z,97.5))],eras=er); print(g,'ratio %.2f (%.2f to %.2f)'%tuple(out[g]['ratio']),er); print('   dose',[('%.2f (%.2f-%.2f) n%d'%v) for v in q],flush=True)
json.dump(dict(bins=B,groups=out),open('dose2.json','w'))
