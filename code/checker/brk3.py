from core import *
A,I,E=moongrid(); cls=classes(A,I); rng=np.random.default_rng(5)
SUB={k:G[k] for k in G}
def est(sp,mask=None,clu='lun',effort=True,strat=None,months=None,resp='pres',thin=0):
    s,d,st,y,o,sid=stack(sp,effort,mask=mask,months=months,resp=resp)
    if strat: st=st*40+ (DY[d]-1)//strat
    if thin: # keep one target day per species x state x thin-day block (random), drop others from the rows
        key=(sid*10**9+s*10**7+d//thin); ev=np.nonzero(y>0)[0]; ev=ev[rng.permutation(len(ev))]
        _,f=np.unique(key[ev],return_index=True); kp=y==0; kp[ev[f]]=True; s,d,st,y,o=[q[kp] for q in(s,d,st,y,o)]
    X=design(cls[s,d],o,d,effort); c={'lun':LUN[d],'year':YR[d],'state-year':s*200+YR[d]-1900}[clu]
    b,V,H=condfit(X,y,st,c); se=np.sqrt(V[0,0]); return np.exp(b[0]),b[0]/se,se
f=lambda r:f"{r[0]:.2f}(z{r[1]:+.1f})"
for nm,sp in G.items():
    m=lambda q:np.broadcast_to(q[None,:],TOT.shape)
    dec=(YR//10)
    print(f"{nm:18s} cluster-year {f(est(sp,clu='year'))} | state-year {f(est(sp,clu='state-year'))} | 10-day strata {f(est(sp,strat=10))} | one catch per 10-day block {f(est(sp,thin=10))} | no day 1/15 {f(est(sp,mask=m((DY!=1)&(DY!=15))))} | raw counts {f(est(sp,resp='count'))} | single-specimen days only {f(est(sp,mask=~(sum(C[t] for t in sp)>1)))} | leave-one-decade {min(est(sp,mask=m(dec!=k))[0] for k in range(190,203)):.2f}-{max(est(sp,mask=m(dec!=k))[0] for k in range(190,203)):.2f} | w/o 1955-64 {f(est(sp,mask=m((YR<1955)|(YR>1964))))}",flush=True)
print('== direct contrast bright-up vs bright-below-horizon (same fullness)')
br=I>.5
for nm,sp in list(G.items())+[(t,[t]) for t in G['spadefoots']+G['night snakes']]:
    s,d,st,y,o,_=stack(sp); 
    X=design(None,o,d,True,[(br&(A>=10))[s,d]*1.,((~br))[s,d]*1.,(br&(A>0)&(A<10))[s,d]*1.]); b,V,H=condfit(X,y,st,LUN[d])
    # same fullness, matched: only 60-98% lit
    print(f"  {nm:22s} {np.exp(b[0]):.2f} z{b[0]/V[0,0]**.5:+.1f}",end='')
    q=(I>.6)&(I<.97)&((A>=10)|(A<=0)); 
    s,d,st,y,o,_=stack(sp,mask=q); X=design(None,o,d,True,[(A>=10)[s,d]*1.,I[s,d]]); b,V,H=condfit(X,y,st,LUN[d]); print(f"   only 60-97% lit evenings: {np.exp(b[0]):.2f} z{b[0]/V[0,0]**.5:+.1f} n{y.sum():.0f}")
print('== night collecting itself vs Moon, no effort term (state-days with a catch)')
for nm,sp in (('toads',G['other toads/frogs']),('gecko',['Coleonyx variegatus']),('sidewinder',['Crotalus cerastes'])):
    for mm in ([4,5],[6,7,8,9]): print(f"  {nm} months {mm}: {f(est(sp,effort=False,months=mm))}",end='')
print()
print('== head-to-head in the same states and months (Jun-Sep): group a / group b ratio of ratios')
def h2h(a,b,states,months):
    R=[]
    z=np.zeros(len(ST),bool); z[[ST.index(x) for x in states]]=1
    for k,sp in enumerate((a,b)):
        q=stack(sp,False,mask=np.broadcast_to(z[:,None],TOT.shape),months=months); R.append(q+[np.full(len(q[0]),k)])
    s,d,st,y,o,_,k=[np.concatenate(t) for t in zip(*R)]; st=st+k*10**8; c=cls[s,d]
    X=np.stack([(c==1)*1.,(c==2)*1.,(c==1)*(k==0)*1.,(c==2)*(k==0)*1.,(DY[d]-15.5)/15*(k==0),(DY[d]-15.5)/15*(k==1)],1)
    b,V,H=condfit(X,y,st,LUN[d]); return f"{np.exp(b[2]):.2f}(z{b[2]/V[2,2]**.5:+.1f})"
mj=['Arizona','California','Nevada']; allst=ST
print(' night snakes/sidewinder AZ+CA+NV',h2h(G['night snakes'],['Crotalus cerastes'],mj,[6,7,8,9]),' night snakes/gecko',h2h(G['night snakes'],['Coleonyx variegatus'],mj,[6,7,8,9]),' night snakes/rattlesnakes all',h2h(G['night snakes'],G['rattlesnakes'],allst,[6,7,8,9]),' night snakes/toads',h2h(G['night snakes'],G['other toads/frogs'],allst,[6,7,8,9]),' spadefoots/other toads',h2h(G['spadefoots'],G['other toads/frogs'],allst,[5,6,7,8,9]),' sidewinder+gecko vs day snakes',h2h(['Crotalus cerastes','Coleonyx variegatus'],G['day snakes'],mj,[6,7,8,9]))
