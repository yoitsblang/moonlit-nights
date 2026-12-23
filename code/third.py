"""Third test: public sightings after dark against night neighbours. usage: third.py"""
import csv,os,numpy as np,datetime as dt,re
from moonup import *
def sun(jd,lat,lon):
    d=jd-2451545.0; r=np.radians; Ms=357.529+.98560028*d; lo=r(280.460+.98564736*d+1.915*np.sin(r(Ms))); e=r(23.439); ra=np.arctan2(np.sin(lo)*np.cos(e),np.cos(lo)); de=np.arcsin(np.sin(e)*np.sin(lo)); st=np.radians((280.46061837+360.98564736629*d+lon)%360); p=np.radians(lat); return np.degrees(np.arcsin(np.sin(p)*np.sin(de)+np.cos(p)*np.cos(de)*np.cos(st-ra)))
def load(names):
    o={}
    for n in names:
        for x in csv.DictReader(open(f'times/{n}.csv',encoding='utf8')):
            m=re.match(r'(\d\d):(\d\d)(?::(\d\d))?.*?([+-]\d\d):?(\d\d)$|(\d\d):(\d\d)(?::(\d\d))?.*Z$',x['time'] or '')
            if not m or not x['lat'] or len(x['date'])<10: continue
            if m[1]: h=int(m[1])+int(m[2])/60; z=int(m[4])+(int(m[5])/60)*(1 if m[4][0]=='+' else -1)
            else: h=int(m[6])+int(m[7])/60; z=0
            la,lo=float(x['lat']),float(x['lon']); j=dt.date.fromisoformat(x['date'][:10]).toordinal()+1721424.5+(h-z)/24; o[x['key']]=(j,la,lo)
    return np.array(list(o.values()))
def prep(names):
    j,la,lo=load(names).T; k=sun(j,la,lo)<-6; j,la,lo=j[k],la[k],lo[k]; lj=j+lo/360+.5; ev=np.floor(lj-.5+1e-9) # local solar date of the evening (noon to noon)
    ordl=ev-1721424.5+.5; ordl=np.floor(lj-.5)-1721425+.0  # ordinal of the evening
    mo=np.array([dt.date.fromordinal(int(q)).month for q in ordl]); e,l=alt(local(ordl,lo,21),la,lo); en,ln=alt(j,la,lo); s=(mo>=4)&(mo<=9)
    return dict(st=(np.floor(la/2)*10000+np.floor(lo/2)*20+mo)[s],lit=((e>10)&(l>.5))[s],dark=(e<0)[s],nlit=((en>10)&(ln>.5))[s],ndark=(en<0)[s],cy=np.floor((ordl-730000)/29.530588)[s].astype(int))
def mh(A,B,a='lit',b='dark',boot=2000,seed=4):
    S=np.unique(np.concatenate([A['st'],B['st']])); cy=np.unique(np.concatenate([A['cy'],B['cy']])); T=[np.zeros((len(cy),len(S))) for _ in range(4)]
    for D,i in ((A,0),(B,2)):
        for q,u in ((D[a],i),(D[b],i+1)): np.add.at(T[u],(np.searchsorted(cy,D['cy'][q]),np.searchsorted(S,D['st'][q])),1)
    def f(w): a_,b_,c_,d_=[w@t for t in T]; n=a_+b_+c_+d_; n=np.where(n>0,n,1); return (a_*d_/n).sum(-1)/(b_*c_/n).sum(-1)
    W=np.random.default_rng(seed).multinomial(len(cy),np.ones(len(cy))/len(cy),boot).astype(float); z=f(W); return f(np.ones(len(cy))),*np.nanpercentile(z,[2.5,97.5]),np.mean(z>=1),int(T[0].sum()),int(T[1].sum()),int(T[2].sum()),int(T[3].sum())
if __name__=='__main__':
    NB={'gecko and sidewinder':['Coleonyx variegatus','Crotalus cerastes'],'gecko only':['Coleonyx variegatus'],'sidewinder only':['Crotalus cerastes']}; P={k:prep(v) for k,v in NB.items()}
    G=[('LEAF-NOSED',['Phyllorhynchus']),('shovel-nosed',['Sonora occipitalis','Sonora annulata']),('lyre',['Trimorphodon']),('glossy',['Arizona elegans']),('long-nosed',['Rhinocheilus lecontei']),('nightsnakes',['Hypsiglena'])]
    for n,v in G:
        A=prep(v)
        for k in NB:
            print('%-13s vs %-21s evening light %.2f (%.2f to %.2f) share>=1 %.4f | finds %d lit %d dark, neighbours %d lit %d dark'%(n,k,*mh(A,P[k])),'| at the moment itself %.2f (%.2f to %.2f)'%mh(A,P[k],'nlit','ndark')[:3],flush=True)
    print('gecko vs sidewinder %.2f (%.2f to %.2f) share>=1 %.4f | %d %d %d %d'%mh(P['gecko only'],P['sidewinder only']))
