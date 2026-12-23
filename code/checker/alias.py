# is the 27.32-day signal just the yearly alias of a 29.53-day effect? simulate events from the fitted 29.53 d model
from core import *
rng=np.random.default_rng(3); j=jd_evening(ORD,-108.)-2451550.1
for nm in('spadefoots','night snakes'):
    s,d,st,y,o,_=stack(G[nm]); w=lambda P:[np.cos(2*np.pi*j[d]/P),np.sin(2*np.pi*j[d]/P)]
    u,g=np.unique(st,return_inverse=True); n=np.bincount(g,y)
    def chi(P,yy,extra=[]):
        X=design(None,o,d,True,w(P)+extra); b,V,H=condfit(X,yy,st,LUN[d]); return b[:2]@np.linalg.solve(V[:2,:2],b[:2]),b,X
    print(nm,'real: 29.53 %.1f 27.32 %.1f 32.13 %.1f | joint fit: 29.53 given 27.32 %.1f ; 27.32 given 29.53 %.1f'%(chi(29.530588,y)[0],chi(27.3217,y)[0],chi(32.128,y)[0],chi(29.530588,y,w(27.3217))[0],chi(27.3217,y,w(29.530588))[0]))
    for true in(29.530588,27.3217):
        c,b,X=chi(true,y); e=np.exp(X@b); p=e/np.bincount(g,e)[g]; mu=np.minimum(p*n[g],1)
        r=[]
        for _ in range(15):
            yy=(rng.random(len(mu))<mu)*1.; k=np.bincount(g,yy)[g]>0; yy=yy*k
            r.append([chi(P,yy)[0] for P in(29.530588,27.3217,32.128)])
        print('   simulated true period %.2f -> mean chi2 at 29.53/27.32/32.13:'%true,np.round(np.mean(r,0),1),' share where 27.32>=29.53: %.2f'%np.mean([q[1]>=q[0] for q in r]))
