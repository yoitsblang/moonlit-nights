"""Attempts to break the third test. usage: break3.py SPECIES"""
import sys,pickle,collections; import third as T; from third import *
OB=pickle.load(open('times/obs.pkl','rb')); SP=sys.argv[1]
def rows(names):
    o={}
    for n in names:
        for x in csv.DictReader(open(f'times/{n}.csv',encoding='utf8')):
            m=re.match(r'(\d\d):(\d\d)(?::(\d\d))?.*?([+-]\d\d):?(\d\d)$|(\d\d):(\d\d)(?::(\d\d))?.*Z$',x['time'] or '')
            if not m or not x['lat'] or len(x['date'])<10: continue
            if m[1]: h=int(m[1])+int(m[2])/60; z=int(m[4])+(int(m[5])/60)*(1 if m[4][0]=='+' else -1)
            else: h=int(m[6])+int(m[7])/60; z=0
            la,lo=float(x['lat']),float(x['lon']); o[x['key']]=(dt.date.fromisoformat(x['date'][:10]).toordinal()+1721424.5+(h-z)/24,la,lo,OB.get(x['key'],x['key']))
    k=list(o); return np.array([o[i][:3] for i in k]),np.array([o[i][3] for i in k])
def full(names):
    a,ob=rows(names); j,la,lo=a.T; k=sun(j,la,lo)<-6; j,la,lo,ob=j[k],la[k],lo[k],ob[k]; ordl=np.floor(j+lo/360)-1721425+1; ordl=np.floor(j+lo/360+.5-.5)-1721425.0
    mo=np.array([dt.date.fromordinal(int(q)).month for q in ordl]); yr=np.array([dt.date.fromordinal(int(q)).year for q in ordl]); e,l=alt(local(ordl,lo,21),la,lo); s=(mo>=4)&(mo<=9); sq=np.floor(la/2)*1000+np.floor(lo/2)
    return {k:v[s] for k,v in dict(st=np.floor(la/2)*10000+np.floor(lo/2)*20+mo,lit=(e>10)&(l>.5),dark=e<0,cy=np.floor((ordl-730000)/29.530588).astype(int),ob=ob,yr=yr,ord=ordl,sq=sq).items()}
sub=lambda D,m:{k:v[m] for k,v in D.items()}
def show(t,A,B):
    r=mh(A,B); print('%-14s %-46s %.2f (%.2f to %.2f) share>=1 %.4f | %d lit %d dark; neighbours %d %d'%(SP,t,*r),flush=True)
A=full([SP]); B=full(['Coleonyx variegatus','Crotalus cerastes']); show('as before',A,B)
both=set(A['ob'])&set(B['ob']); a=sub(A,np.isin(A['ob'],list(both))); b=sub(B,np.isin(B['ob'],list(both))); print(SP,'observers with both',len(both)); show('same people only',a,b)
code={o:i for i,o in enumerate(sorted(both))}; ao,bo=dict(a),dict(b); ao['st']=np.array([code[o] for o in a['ob']],float); bo['st']=np.array([code[o] for o in b['ob']],float); show('each person against themself',ao,bo)
def one(D): _,i=np.unique(np.stack([D['sq'],D['ord']],1),axis=0,return_index=True); m=np.zeros(len(D['ord']),bool); m[i]=1; return sub(D,m)
show('one find per square and evening',one(A),one(B)); show('to 2019',sub(A,A['yr']<2020),sub(B,B['yr']<2020)); show('from 2020',sub(A,A['yr']>=2020),sub(B,B['yr']>=2020))
top=[o for o,_ in collections.Counter(A['ob']).most_common(10)]; show('without its ten busiest observers',sub(A,~np.isin(A['ob'],top)),sub(B,~np.isin(B['ob'],top)))
