"""Evening moonlight in museum snakes, and the people check. usage: gbif_snake.py"""
import gbif_test as gt, gbif_eve as ge, numpy as np
from moonup import *; import datetime as dt
C=dict(ge.C); C.update({'California':(35,-117.5),'Nevada':(38,-116.5)})
frog={s:gt.days('Anura',s) for s in gt.ST}
# people check: how many state-days with a frog, moonlit evening against dark evening, compared with all calendar days of the same state and half-month
def people(A):
    N=dict(ev=0,dk=0); E=dict(ev=0.,dk=0.); base=np.arange(dt.date(1900,1,1).toordinal(),dt.date(2026,1,1).toordinal()); da=[dt.date.fromordinal(int(j)) for j in base]; mk=np.array([(d.month-1)*2+(d.day>15) for d in da]); yr=np.array([d.year for d in da]); d1=np.array([d.day==1 or (d.month,d.day)==(12,31) for d in da]); cyc=[]
    for s,a in A.items():
        if s not in C or len(a)<40: continue
        la,lo=C[s]; e,lit=alt(local(base.astype(float),lo,21),la,lo); ev=(e>10)&(lit>.5); dk=e<0; got=np.isin(base,[x.toordinal() for x in a])&~d1; key=(yr-1900)*24+mk; tot=np.bincount(key,got,126*24); nev=np.bincount(key,ev&~d1,126*24); ndk=np.bincount(key,dk&~d1,126*24); nn=np.bincount(key,~d1,126*24)
        N['ev']+=int((got&ev).sum()); N['dk']+=int((got&dk).sum()); E['ev']+=(tot*nev/nn).sum(); E['dk']+=(tot*ndk/nn).sum()
    return N['ev'],N['ev']/E['ev'],N['dk'],N['dk']/E['dk']
print('frog days: moonlit evenings %d, %.3f of expected; dark evenings %d, %.3f of expected'%people(frog))
FAM=['Colubridae','Viperidae','Elapidae','Leptotyphlopidae']; SS=[s for s in C]
def merge(L,s):
    o={}
    for t in L: o.update(gt.days(t,s))
    return o
sn={s:merge(FAM,s) for s in SS}; print('snake days: moonlit evenings %d, %.3f of expected; dark evenings %d, %.3f of expected'%people(sn))
ge.A=sn; ge.ST=SS; ge.C=C
G=dict(three=['Hypsiglena','Rhinocheilus lecontei','Arizona elegans'],day=['Masticophis flagellum','Thamnophis elegans','Pituophis catenifer','Salvadora'],rattlers=['Crotalus atrox','Crotalus scutulatus','Crotalus cerastes'])
L=[('NIGHT SNAKES together',G['three'])]+[(t,[t]) for t in G['three']]+[('RATTLESNAKES together',G['rattlers'])]+[(t,[t]) for t in G['rattlers']+['Crotalus viridis','Lampropeltis getula','Tantilla']]+[('DAY SNAKES together',G['day'])]+[(t,[t]) for t in G['day']]
for nm,g in L:
    try: q=ge.test(np.concatenate([ge.rows(t) for t in g]),2000)
    except Exception as e: print(nm,'too few',repr(e)[:60]); continue
    print('%-24s evening light z %.2f p %.4f | cosine z %.2f | moonlit evening %.2f (%d), dark evening %.2f (%d), after midnight only %.2f, none %.2f | ratio %.2f'%(nm,q[0],q[2],q[3],q[4],q[8],q[5],q[9],q[6],q[7],q[4]/q[5]),flush=True)
