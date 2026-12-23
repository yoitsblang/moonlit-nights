import json,re,collections,sys
import core
from core import *
A,I,E=moongrid(); cls=classes(A,I); rng=np.random.default_rng(11)
J=json.load(open('new3.json')); L=[]
print('states with nonmatching names:',{x['stateProvince'] for r in J.values() for x in r.values()}-set(ST))
Sx={s.lower():i for s,i in si.items()}
rec={}
for g,r in J.items():
    rec[g]=[]; fm=collections.Counter()
    for x in r.values():
        t=x['eventDate'] or ''; ok=re.fullmatch(r'\d{4}-\d\d-\d\d',t); tt=re.fullmatch(r'\d{4}-\d\d-\d\dT[\d:.Z+-]+',t) 
        fm['day' if ok else 'time' if tt else 'range' if '/' in t else 'month/year/none']+=1
        if not ok or not x['stateProvince'] or x['stateProvince'].lower() not in Sx: continue
        o=dt.date.fromisoformat(t).toordinal()-O0
        if 0<=o<N: rec[g].append((Sx[x['stateProvince'].lower()],o,x))
    print(g,dict(fm),'usable',len(rec[g]))
def setC(filt=lambda x:True,groups=J):
    for g in groups:
        a=np.zeros((len(ST),N),np.int32)
        for s,o,x in rec[g]:
            if filt(x): a[s,o]+=1
        core.C[g]=a
setC()
sets=[('Phyllorhynchus',['Phyllorhynchus']),('Shovel-nosed',['Shovel-nosed']),('Trimorphodon',['Trimorphodon']),('POOLED',list(J))]
def rr(sp,**kw):
    try: return ratio(sp,cls,**kw)
    except Exception: return (np.nan,)*3+(0,0)
f=lambda r:f"{r[0]:.2f}(z{r[2]:+.1f},n{r[3]+r[4]:.0f})"
m=lambda q:np.broadcast_to(q[None,:],TOT.shape)
br=I>.5; dec=YR//10
def same(sp):
    s,d,st,y,o,_=stack(sp); X=design(None,o,d,True,[(br&(A>=10))[s,d]*1.,((~br))[s,d]*1.,(br&(A>0)&(A<10))[s,d]*1.]); b,V,H=condfit(X,y,st,LUN[d])
    X=design(None,o,d,True,[(br&(A>=10))[s,d]*1.,(br&(A<=0))[s,d]*1.,((~br)&(A>0))[s,d]*1.,(br&(A>0)&(A<10))[s,d]*1.]); c,W,H=condfit(X,y,st,LUN[d])
    return f"same-fullness up/down {np.exp(b[0]):.2f}(z{b[0]/V[0,0]**.5:+.1f}) | not-yet-risen vs dark {np.exp(c[1]):.2f}(z{c[1]/W[1,1]**.5:+.1f}) | crescent up {np.exp(c[2]):.2f}(z{c[2]/W[2,2]**.5:+.1f})"
if __name__=='__main__':
  for nm,sp in sets:
    r=rr(sp); print(f"\n### {nm}: MAIN {f(r)} se {r[1]:.3f} up {r[3]:.0f} down {r[4]:.0f} | no effort {f(rr(sp,effort=False))} | {same(sp)}")
    print('  states:',' '.join(f"{ST[i][:8]}:{f(rr(sp,states=[i]))}" for i in range(len(ST)) if sum((core.C[t][i]>0).sum() for t in sp)>=40))
    v={ST[i]:rr(sp,states=[j for j in range(len(ST)) if j!=i]) for i in range(len(ST))}
    print('  leave-one-state-out %.2f-%.2f'%(min(x[0] for x in v.values()),max(x[0] for x in v.values())),'worst',f(max(v.values(),key=lambda x:x[0])))
    print('  decades:',' '.join(f"{k*10}:{f(rr(sp,mask=m(dec==k)))}" for k in range(190,203)))
    v=[rr(sp,mask=m(dec!=k)) for k in range(190,203)]; print('  leave-one-decade-out %.2f-%.2f'%(min(x[0] for x in v),max(x[0] for x in v)),'worst',f(max(v,key=lambda x:x[0])))
    print('  single-specimen days only',f(rr(sp,mask=~(sum(core.C[t] for t in sp)>1))),'| >=2',end=' ')
    sv={t:core.C[t].copy() for t in sp}
    for t in sp: core.C[t]=np.where(sv[t]>1,sv[t],0)
    print(f(rr(sp)))
    for t in sp: core.C[t]=sv[t]
    print('  months:',' '.join(f"{k}:{f(rr(sp,months=q))}" for k,q in(('MarApr',[3,4]),('May',[5]),('Jun',[6]),('Jul',[7]),('Aug',[8]),('SepOct',[9,10]))))
    for fld,mn in(('institutionCode',60),('recordedBy',25)):
        cn=collections.Counter((x[fld] or 'blank') for t in sp for _,_,x in rec[t]); nd={}
        for t in sp:
            for s,o,x in rec[t]: nd.setdefault(x[fld] or 'blank',set()).add((t,s,o))
        top=[k for k,_ in sorted(nd.items(),key=lambda q:-len(q[1]))[:10]]; tot=sum(cn.values()); lo={};on={}
        for k in top:
            setC(lambda x:(x[fld] or 'blank')!=k); lo[k]=rr(sp)
            if len(nd[k])>=mn: setC(lambda x:(x[fld] or 'blank')==k); on[k]=rr(sp)
        setC()
        print(f"  {fld}: leave-one-out {min(x[0] for x in lo.values()):.2f}-{max(x[0] for x in lo.values()):.2f} worst {f(max(lo.values(),key=lambda x:x[0]))}; share/alone:",' '.join(f"{k[:22]}[{cn[k]/tot:.0%},{len(nd[k])}d]{f(on[k]) if k in on else ''}" for k in top))
