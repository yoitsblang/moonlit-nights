from r_core import *
e=classify(d); C=cem&dk; O=oth&dk; S=snk&dk
print('--- observers')
vo=pd.Series(d.obs.values[C]).value_counts(); print('Cem observers',len(vo),'top counts',vo.head(8).tolist())
co=np.isin(d.obs.values,vo.index)
run('controls: only people who also logged a Cem',C,O&co,e)
run('  same, snakes',C,S&co,e)
run('each person vs self (any place, 45d, 1.5h)',C,O,e,km=1e5,dd=45,hh=1.5,sameobs=True)
run('  same, snakes',C,S,e,km=1e5,dd=45,hh=1.5,sameobs=True)
run('  person vs self, 60d 2h',C,O,e,km=1e5,dd=60,hh=2,sameobs=True)
run('drop 10 top Cem observers',C&~np.isin(d.obs.values,vo.index[:10]),O&~np.isin(d.obs.values,vo.index[:10]),e)
r=np.random.default_rng(0); ix=np.where(C)[0]; ix=r.permutation(ix); one=pd.Series(ix).groupby(d.obs.values[ix]).first().values
C1=np.zeros(len(d),bool);C1[one]=True; run('one random Cem per observer',C1,O,e)
print('--- comparison choice')
for n,g in(('Pantherophis',['Pantherophis']),('Agkistrodon',['Agkistrodon']),('Nerodia',['Nerodia']),('Hemidactylus',['Hemidactylus']),('Anolis (sleeping)',['Anolis']),('small secretive: Storeria Virginia Diadophis Tantilla',['Storeria','Virginia','Diadophis','Tantilla','Haldea','Carphophis','Rhadinaea']),('road snakes: Lampropeltis Crotalus Sistrurus Micrurus Farancia Heterodon Pituophis',['Lampropeltis','Crotalus','Sistrurus','Micrurus','Farancia','Heterodon','Pituophis'])):
    run('vs '+n[:42],C,d.genus.isin(g).values&dk,e,nb=500)
print('--- definitions')
run('sun<-6 instead of -12',cem,oth,e)
run('sun<-18',C&(d.sun<-18).values,O&(d.sun<-18).values,e)
run('ill>=.8, alt>=20 vs down',C,O,classify(d,.8,20))
run('any Moon up (alt>0) vs down',C,O,classify(d,0,0))
s=d.sec.values; rd=(s%60==0)
print('share second==0: Cem %.2f oth %.2f'%(rd[C].mean(),rd[O].mean()))
run('drop times with :00 seconds',C&~rd,O&~rd,e)
cu=d.coordinateuncertaintyinmeters.values
print('coord unc >20km Cem %.2f oth %.2f'%(np.nanmean(cu[C]>20000),np.nanmean(cu[O]>20000)))
