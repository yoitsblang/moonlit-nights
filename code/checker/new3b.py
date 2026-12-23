from new3 import *
from core import fake_moon
P=['Phyllorhynchus']; al=list(J)
print('\n--- Phyllorhynchus: roads (cells) and collectors')
for size in(0.25,1.0):
    cell=lambda x:(np.floor(x['decimalLatitude']/size),np.floor(x['decimalLongitude']/size)) if x['decimalLatitude'] is not None and x['decimalLongitude'] is not None else None
    nd={}
    for s,o,x in rec[P[0]]: nd.setdefault(cell(x),set()).add((s,o))
    top=sorted(nd,key=lambda k:-len(nd[k]))[:12]; lo=[];on=[]
    for k in top:
        setC(lambda x:cell(x)!=k,P); lo.append(rr(P)); setC(lambda x:cell(x)==k,P); on.append(rr(P))
    print(f" cell {size} deg: {len(nd)} cells; leave-one-cell-out {min(r[0] for r in lo):.2f}-{max(r[0] for r in lo):.2f}; biggest:",' '.join((('nocoord' if k is None else f"{k[0]*size:.2f},{k[1]*size:.2f}")+f"[{len(nd[k])}d]{f(r)}") for k,r in zip(top,on)))
    if size==.25:
        b=set(top[:10])-{None}; setC(lambda x:cell(x) not in b,P); print('   without the ten biggest 0.25-deg cells together',f(rr(P)))
cnt=collections.Counter()
for s,o,x in rec[P[0]]: cnt[(x['county'] or '?')]+=1
print(' counties',cnt.most_common(8))
cy=[k for k,_ in cnt.most_common(8) if k!='?']; v={}
for k in cy: setC(lambda x:x['county']!=k,P); v[k]=rr(P)
print(' leave-one-county-out',' '.join(f"{k}:{f(r)}" for k,r in v.items()))
for pat in('klauber','shaw','perkins','ott','klauber|shaw|perkins|ott|san diego zoo|hensley'):
    q=re.compile(pat,re.I); n=sum(bool(q.search(x['recordedBy'] or '')) for _,_,x in rec[P[0]]); setC(lambda x:not q.search(x['recordedBy'] or ''),P); a=rr(P); setC(lambda x:bool(q.search(x['recordedBy'] or '')),P); print(f" name~{pat}: {n} specimens; without {f(a)}; only {f(rr(P))}")
setC()
# biggest nights dropped; one catch per 10 days; species
by=np.sort(core.C[P[0]].ravel())[::-1]; print(' biggest state-nights',by[:8],' distinct collectors',len({x['recordedBy'] for _,_,x in rec[P[0]]}),' share of specimens on nights>=5: %.2f'%(by[by>=5].sum()/by.sum()))
for sp in('decurtatus','browni'): setC(lambda x:sp in(x['species'] or ''),P); print('  P.',sp,f(rr(P)),end=';')
setC()
def thin(sp,strat=None,k=0):
    s,d,st,y,o,sid=stack(sp)
    if strat: st=st*40+(DY[d]-1)//strat
    if k:
        key=sid*10**9+s*10**7+d//k; ev=np.nonzero(y>0)[0]; ev=ev[rng.permutation(len(ev))]; _,u=np.unique(key[ev],return_index=True); kp=y==0; kp[ev[u]]=True; s,d,st,y,o=[q[kp] for q in(s,d,st,y,o)]
    X=design(cls[s,d],o,d); b,V,H=condfit(X,y,st,LUN[d]); return f"{np.exp(b[0]):.2f}(z{b[0]/V[0,0]**.5:+.1f})"
print()
proof={'toad':sum(C[t] for t in G['other toads/frogs'])>0,'sidewinder':C['Crotalus cerastes']>0,'gecko':C['Coleonyx variegatus']>0,'day snake':sum(C[t] for t in G['day snakes'])>0}
def h2h(a,b,months=[5,6,7,8,9]):
    z=np.isin(np.array(ST),['Arizona','California','Nevada']); R=[]
    for k,sp in enumerate((a,b)): q=stack(sp,False,mask=np.broadcast_to(z[:,None],TOT.shape),months=months); R.append(q+[np.full(len(q[0]),k)])
    s,d,st,y,o,_,k=[np.concatenate(t) for t in zip(*R)]; st=st+k*10**8; c=cls[s,d]
    X=np.stack([(c==1)*1.,(c==2)*1.,(c==1)*(k==0)*1.,(c==2)*(k==0)*1.,(DY[d]-15.5)/15*(k==0),(DY[d]-15.5)/15*(k==1)],1)
    b,V,H=condfit(X,y,st,LUN[d]); return f"{np.exp(b[2]):.2f}(z{b[2]/V[2,2]**.5:+.1f})"
j=jd_evening(ORD,-112.)-2451550.1
sg={nm:stack(sp) for nm,sp in sets}; Z={nm:[] for nm in sg}
for it in range(60):
    ph=rng.uniform(0,360,125); a=np.empty_like(A);i=np.empty_like(A)
    for k in range(len(ST)):
        jd=jd_evening(ORD,LON[k]); el=(E[k]+ph[YR-1900])%360; a[k]=altaz((sunlon((jd-2451545.)/36525)+el)%360,0*el,jd,LAT[k],LON[k]); i[k]=(1-np.cos(el*np.pi/180))/2
    c=classes(a,i)
    for nm,(s,d,st,y,o,_) in sg.items(): Z[nm].append(condfit(design(c[s,d],o,d),y,st,LUN[d])[0][0])
for nm,sp in sets:
    s,d,st,y,o,_=sg[nm]; ch=[]
    for p in(29.530588,27.3217,28,31,33):
        w=2*np.pi*j[d]/p; b,V,H=condfit(design(None,o,d,True,[np.cos(w),np.sin(w)]),y,st,LUN[d]); ch.append(b[:2]@np.linalg.solve(V[:2,:2],b[:2]))
    hs=[]
    for h in(20,22,24,26):
        a,i,_=moongrid(hour=h); hs.append(f"{h}h:{ratio(sp,classes(a,i))[0]:.2f}(z{ratio(sp,classes(a,i))[2]:+.1f})")
    lr=np.log(rr(sp)[0]); print(f"{nm}: 10-day windows {thin(sp,strat=10)}, one per 10 d {thin(sp,k=10)} | days proven:",' '.join(f"{k}:{f(rr(sp,mask=v))}" for k,v in proof.items()),f"| vs sidewinder {h2h(sp,['Crotalus cerastes'])} vs gecko {h2h(sp,['Coleonyx variegatus'])} | chi2 29.53/27.3/28/31/33:",np.round(ch,1),f"| random phase sd {np.std(Z[nm]):.3f} mean {np.mean(Z[nm]):+.3f} z {(lr-np.mean(Z[nm]))/np.std(Z[nm]):+.1f} | hours",*hs,flush=True)
