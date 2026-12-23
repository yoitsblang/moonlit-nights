"""Same comparison with the Moon's calendar moved by 2 to 27 days: the drop must vanish on average"""
import third as T, numpy as np; from third import *
def prep2(names,sh):
    j,la,lo=C[tuple(names)]; ordl=np.floor(j+lo/360)-1721425.0; mo=np.array([dt.date.fromordinal(int(q)).month for q in ordl]); s=(mo>=4)&(mo<=9); e,l=alt(local(ordl+sh,lo,21),la,lo)
    return dict(st=(np.floor(la/2)*10000+np.floor(lo/2)*20+mo)[s],lit=((e>10)&(l>.5))[s],dark=(e<0)[s],cy=np.floor((ordl-730000)/29.530588)[s].astype(int))
C={}
for v in (['Phyllorhynchus'],['Arizona elegans'],['Coleonyx variegatus','Crotalus cerastes']):
    j,la,lo=load(v).T; k=sun(j,la,lo)<-6; C[tuple(v)]=(j[k],la[k],lo[k])
for v in (['Phyllorhynchus'],['Arizona elegans']):
    o={}
    for sh in range(0,30): o[sh]=mh(prep2(v,sh),prep2(['Coleonyx variegatus','Crotalus cerastes'],sh),boot=2)[0]
    print(v[0],'true %.2f'%o[0],'| average over the whole shifted month %.2f (geometric)'%np.exp(np.mean(np.log(list(o.values())))),'| lowest shift',min(o,key=o.get),'days %.2f'%min(o.values()),'| by shift',' '.join('%.2f'%o[i] for i in range(30)),flush=True)
