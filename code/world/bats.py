"""Bat predictions of RULES.md. usage: bats.py (after screen2.py genus Chiroptera Rodentia)"""
import sys; sys.argv=['x','genus']; from screen2 import *
from math import erf,sqrt
CAN='Artibeus Dermanura Uroderma Vampyressa Vampyriscus Vampyrodes Platyrrhinus Chiroderma Mesophylla Enchisthenes Ametrida Centurio Sphaeronycteris'.split(); UND='Carollia Rhinophylla Glossophaga Lonchophylla Anoura Sturnira Micronycteris Lophostoma Tonatia Trachops Mimon Gardnerycteris Phyllostomus'.split()
def infl(T):
    x,p,L,c=T; a,b=L==1,L==0; X,E,Y,F=x[a].sum(),p[a].sum(),x[b].sum(),p[b].sum(); A,B=X/E,Y/F; z=np.where(a,(x-A*p)/X,0)-np.where(b,(x-B*p)/Y,0); return np.log(A/B),c,z
def join(T,keys): v=[T[k] for k in keys if k in T]; return [np.concatenate(z) for z in zip(*v)]
def diff(T1,T2):
    q1,c1,z1=infl(T1); q2,c2,z2=infl(T2); m=min(c1.min(),c2.min()); n=max(c1.max(),c2.max())-m+1; d=np.bincount(c1-m,z1,n)-np.bincount(c2-m,z2,n); se=sqrt((d**2).sum()); z=(q1-q2)/se; return np.exp(q1-q2),np.exp(q1-q2-1.96*se),np.exp(q1-q2+1.96*se),z,.5*(1+erf(z/sqrt(2)))
if __name__=='__main__':
    global MIN
    import screen2; screen2.MIN=100
    gn,o,REG=tables('Chiroptera'); ix={g:i for i,g in enumerate(gn)}; T={gn[k]:v for k,v in moon(o,REG).items()}
    a,b=join(T,CAN),join(T,UND); print('canopy %.2f (%.2f-%.2f) z %.1f'%ratio(a)[:4],'| undergrowth %.2f (%.2f-%.2f) z %.1f'%ratio(b)[:4],'| canopy against undergrowth %.2f (%.2f-%.2f) z %.1f one-sided p %.5f'%diff(a,b))
    for k in CAN+UND+['Desmodus','Noctilio','Rhynchonycteris','Pteronotus','Mormoops','Molossus','Tadarida','Myotis','Eptesicus','Lasiurus','Rhinolophus','Hipposideros','Pteropus','Cynopterus','Rousettus','Epomophorus']:
        r=ratio(T[k]) if k in T else None; print('   %-15s'%k,'%.2f (%.2f-%.2f) z %.1f n %d'%(*r[:4],r[5]+r[6]) if r else 'too few')
    for P in FAKE:
        F={gn[k]:v for k,v in moon(o,REG,P).items()}; print('   made-up',P,'canopy against undergrowth %.2f (%.2f-%.2f) z %.1f'%diff(join(F,CAN),join(F,UND))[:4])
    # bats against rodents: same place, same half-month
    B,R=load('Chiroptera'),load('Rodentia'); X=[]; ok=[r for r,v in POS.items() if v[2]>=20]
    def days(t): d={}; [d.setdefault(r,set()).add(y) for r,y in zip(t['reg'].to_pylist(),t['ymd'].to_pylist())]; return d
    b,r=days(B.group_by(['reg','ymd']).aggregate([])),days(R.group_by(['reg','ymd']).aggregate([]))
    for g in ok:
        U=sorted(b.get(g,set())|r.get(g,set()))
        if len(b.get(g,()))<30 or len(r.get(g,()))<30: continue
        q=[]
        for y in U:
            try: q.append((dt.date(y//10000,y//100%100,y%100).toordinal(),H24[y//100%100-1,y%100-1],y in b[g]))
            except ValueError: pass
        d,h,x=np.array(q).T; n=np.bincount(h,minlength=24); p=(np.bincount(h,x,24)/np.maximum(n,1))[h]; L,c=light(d,*POS[g][:2]); X.append((x.astype(float),p,L,c,np.full(len(d),POS[g][0])))
    Z=[np.concatenate(z) for z in zip(*X)]; print('bats among bat and rodent days: %.3f (%.3f-%.3f) z %.1f'%ratio(Z[:4])[:4],len(X),'regions'); la=abs(Z[4])
    for n,m in (('within 15 degrees of the equator',la<15),('15 to 30',(la>=15)&(la<30)),('30 to 45',(la>=30)&(la<45)),('beyond 45',la>=45)): print('   ',n,'%.3f (%.3f-%.3f) z %.1f'%ratio([v[m] for v in Z[:4]])[:4])
