from r_core import *
from r_eph import state
import time; t0=time.time()
e=classify(d); C=cem&dk; O=oth&dk; S=snk&dk
la=d.decimallatitude.values; lo=d.decimallongitude.values
def own(mask):
    i=np.where(mask&(e!=0))[0]; ks=np.arange(-29,30); ks=ks[ks!=0]
    j=(d.jd.values[i][:,None]+ks).ravel(); sa,ma,ill,ph,lux=state(j,np.repeat(la[i],58),np.repeat(lo[i],58))
    return e[i],d.li.values[i],((ill>=.5)&(ma>=10)).reshape(len(i),-1).sum(1),(ma<0).reshape(len(i),-1).sum(1)
def ownor(x,l,b,k,w=None):
    n=b+k; wc=1 if w is None else w[l]; return (wc*(x==1)*k/n).sum()/(wc*(x==-1)*b/n).sum()
def ownrun(name,mask,nb=600):
    q=own(mask); o=ownor(*q); r=np.random.default_rng(3); bs=np.log([ownor(*q,r.multinomial(NL,np.ones(NL)/NL)) for _ in range(nb)]); bs=bs[np.isfinite(bs)]
    print(f'{name:50s} own-night OR {o:.2f} [{np.exp(np.percentile(bs,2.5)):.2f},{np.exp(np.percentile(bs,97.5)):.2f}] n={len(q[0])}',flush=True)
co=np.isin(d.obs.values,d.obs.values[C])
print('--- effort: do Cem people go out less under the Moon?')
ownrun('Cemophora',C); ownrun('other snakes by people who logged a Cem',S&co); ownrun('other snakes by everyone else',S&~co)
nc=pd.Series(d.obs.values[C]).value_counts(); multi=np.isin(d.obs.values,nc.index[nc>=3]); ownrun('other snakes by people with >=3 Cem',S&multi)
run('controls: other snakes by people with >=3 Cem',C,S&multi,e)
# self-vs-self: same subset of cases, ordinary controls
ci,x,l,B,K=sets(C,O,e,km=1e5,dd=60,hh=2,sameobs=True); ok=(B+K).sum(1)>0; sub=np.zeros(len(d),bool); sub[ci[ok]]=True
run('ordinary controls, cases with a self-control',sub,O,e)
run('ordinary controls, cases without self-control',C&~sub,O,e)
# self controls: any date of year, any hour within 1.5
run('person vs self, any season, 1h',C,O,e,km=1e5,dd=366,hh=1,sameobs=True)
run('person vs self, 90d 1.5h, one per case night',C,O,e,km=300,dd=90,hh=1.5,sameobs=True)
print('--- same snake photographed by several people')
g=pd.DataFrame(dict(i=np.where(C)[0],n=d.night.values[C],a=np.round(la[C]/0.2),b=np.round(lo[C]/0.2))); f=g.drop_duplicates(['n','a','b']).i.values
C2=np.zeros(len(d),bool);C2[f]=True; run('one Cem per night per 0.2 deg',C2,O,e)
g2=g.drop_duplicates(['n']).i.values; C3=np.zeros(len(d),bool);C3[g2]=True; run('one Cem per night anywhere',C3,O,e)
print('--- influence')
li=d.li.values; v=[]
for k in np.unique(li[C&(e!=0)]): v.append(run('',C&(li!=k),O&(li!=k),e,nb=2,show=False)[0])
print('leave one lunar month out: OR range %.2f-%.2f'%(min(v),max(v)))
v={int(y):round(run('',C&(d.yr.values!=y),O,e,nb=2,show=False)[0],2) for y in range(2017,2027)}; print('leave one year out',v)
cell=np.floor(la).astype(int)*1000+np.floor(lo).astype(int); top=pd.Series(cell[C]).value_counts().index[0]; print('top cell SW corner lat,lon',la[cell==top].min().round(1),lo[cell==top].min().round(1))
run('drop top cell',C&(cell!=top),O,e); run('top cell only',C&(cell==top),O,e)
run('first half: to 2023',C&(d.yr.values<=2023),O,e); run('second half: 2024-26',C&(d.yr.values>=2024),O,e)
fl=(la<31)&(lo>-87.6)&~((lo>-82.0)&(la>30.75)); s6=(d.sun<-6).values
run('outside Florida, sun<-6',cem&~fl,oth,e); run('outside Florida, vs same lunar month, sun<-6',cem&~fl,oth,e,samemon=True,km=300)
# difference FL - nonFL
def bsd(m):
    q=sets(m,O,e); r=np.random.default_rng(4); return np.log(mh(*q)[0]),np.array([np.log(mh(*q,r.multinomial(NL,np.ones(NL)/NL).astype(np.float32))[0]) for _ in range(1000)])
a,A=bsd(C&fl); b,Bb=bsd(C&~fl); D=(Bb-A)[np.isfinite(Bb-A)]; print('ratio outside/inside Florida %.2f [%.2f,%.2f]'%(np.exp(b-a),*np.exp(np.percentile(D,[2.5,97.5]))))
cu=d.coordinateuncertaintyinmeters.values; run('Cem with coord unc <1km',C&(cu<1000),O&(cu<1000),e)
run('C. coccinea only',C&(d.species=='Cemophora coccinea').values,O,e); print(d.species[C].value_counts().to_dict())
run('hour +-0.33h',C,O,e,hh=.33); run('doy +-7',C,O,e,dd=7,hh=.75)
print('--- whole-night total: phase class ignoring altitude, by illumination')
ill=d.ill.values
f=np.zeros(len(d),int); f[ill>=.75]=1; f[ill<.25]=-1; run('lit >=.75 vs <.25 (all hours)',C,O,f)
print('t',time.time()-t0)
