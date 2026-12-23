import sys,numpy as np; sys.path[:0]=['F:/MoonLife','F:/MoonLife/world']
from moonup import alt; from third import sun,mh; import collections,datetime as dt
D=np.load('inat2.npz'); jd,la,lo,g=[D[k] for k in ('jd','la','lo','g')]; SH=float(sys.argv[1]) if len(sys.argv)>1 else 0; jd=jd+SH/24
k=np.zeros(len(jd),bool); el=np.empty(len(jd))
for i in range(0,len(jd),500000): el[i:i+500000]=sun(jd[i:i+500000],la[i:i+500000],lo[i:i+500000])
k=el<-6; day=collections.Counter(g); nt=collections.Counter(g[k]); print('shift',SH,'h; after dark',k.sum(),'of',len(k)); 
if not SH: print('share after dark:',{x:round(nt[x]/day[x],3) for x in ('Sceloporus','Podarcis','Agama','Uta','Coleonyx','Hemidactylus','Phyllorhynchus','Telescopus','Echis','Cemophora','Nephrurus','Pantherophis','Lampropeltis')})
jd,la,lo,g=jd[k],la[k],lo[k],g[k]; en=np.empty(len(jd)); ln=np.empty(len(jd))
for i in range(0,len(jd),500000): en[i:i+500000],ln[i:i+500000]=alt(jd[i:i+500000],la[i:i+500000],lo[i:i+500000])
o=np.floor(jd+lo/360-.5+.5).astype(int)-1721425; mo=np.array([dt.date.fromordinal(int(q)).month for q in np.unique(o)]); mo=mo[np.unique(o,return_inverse=True)[1]]
st=(np.floor(la/2)+100)*100000+(np.floor(lo/2)+100)*100+mo; cy=np.floor((o-730000)/29.530588).astype(int); P=dict(st=st,cy=cy,lit=(en>10)&(ln>.5),dark=en<0)
def sub(m): return {a:b[m] for a,b in P.items()}
def test(x,boot=1000,Q=None):
    A=g==x; q=Q or P; s=np.isin(st,np.unique(st[A])); return mh({a:b[A] for a,b in q.items()},{a:b[~A&s] for a,b in q.items()},boot=boot)
if __name__=='__main__':
    for x in ('Telescopus','Echis','Cemophora','Nephrurus','Pantherophis','Lampropeltis','|','Phyllorhynchus','Arizona','Hypsiglena','Rhinocheilus'):
        if x=='|': print('controls:'); continue
        r=test(x); print('  %-15s %.2f (%.2f-%.2f) share>=1 %.4f | %d lit %d dark, others %d lit %d dark'%(x,*r),flush=True)
