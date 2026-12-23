from r_core import *
e=classify(d); C=cem&dk; O=oth&dk; S=snk&dk
la=d.decimallatitude.values; lo=d.decimallongitude.values; nt=d.night.values; ob=d.obs.values
fl=(la<31)&(lo>-87.6)&~((lo>-82.0)&(la>30.75))
def boot(case,ctrl,W,**kw):
    q=sets(case,ctrl,e,**kw)[1:]; return np.log(mh(*q)[0]),np.array([np.log(mh(*q,w)[0]) for w in W])
r=np.random.default_rng(4); W=[r.multinomial(NL,np.ones(NL)/NL).astype(np.float32) for _ in range(1000)]
a,A=boot(C&fl,O,W); b,B2=boot(C&~fl,O,W); D=(B2-A)[np.isfinite(B2-A)]; print('ratio outside/inside Florida %.2f [%.2f,%.2f]'%(np.exp(b-a),*np.exp(np.percentile(D,[2.5,97.5]))))
run('in Florida only',C&fl,O&fl,e)
cu=d.coordinateuncertaintyinmeters.values; run('coord unc <1km',C&(cu<1000),O&(cu<1000),e)
print(d.species[C].value_counts().to_dict())
run('hour +-0.33h',C,O,e,hh=.33); run('doy +-7, 0.75h',C,O,e,dd=7,hh=.75)
f=np.zeros(len(d),int); ill=d.ill.values; f[ill>=.75]=1; f[ill<.25]=-1; run('any hour, lit >=.75 vs <.25 (ignores altitude)',C,O,f)
print('--- same person, excluding own Cem nights from controls')
cn=set(zip(ob[C].tolist(),nt[C].tolist())); onc=np.array([(x,y) in cn for x,y in zip(ob.tolist(),nt.tolist())])
for n,ctl in(('all squamates',O&~onc),('snakes',S&~onc)):
    run('person-nights without Cem as controls, '+n[:12],C,ctl,e,km=1e5,dd=60,hh=2,sameobs=True)
    run('   any season',C,ctl,e,km=1e5,dd=366,hh=2,sameobs=True)
print('--- paired: same cases, self controls vs ordinary controls')
ci,x,l,B,K=sets(C,O,e,km=1e5,dd=60,hh=2,sameobs=True); sub=np.zeros(len(d),bool); sub[ci[(B+K).sum(1)>0]]=True
a,A=boot(sub,O,W,km=1e5,dd=60,hh=2,sameobs=True); b,B2=boot(sub,O,W); D=(A-B2)[np.isfinite(A-B2)]; print('self/ordinary ratio %.2f [%.2f,%.2f]'%(np.exp(a-b),*np.exp(np.percentile(D,[2.5,97.5]))))
print('--- controls = other snakes by Cem people, reference genera done the same way (people who logged genus g)')
res=[]
for g in ['Cemophora','Lampropeltis','Crotalus','Diadophis','Farancia','Coluber','Virginia','Opheodrys','Sistrurus','Thamnophis','Storeria','Pantherophis','Agkistrodon','Nerodia','Rhadinaea','Liodytes','Python']:
    m=(d.genus==g).values&dk; o=run(g+' vs same people',m,(d.genus!=g).values&dk&d.snake.values,e,nb=300,km=1e5,dd=60,hh=2,sameobs=True)
