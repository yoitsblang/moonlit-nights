"""Evening moonlight test on museum rows. usage: gbif_eve.py"""
import numpy as np,collections,datetime as dt; from gbif_test import *; from moonup import *
C={'Arizona':(33,-111.5),'New Mexico':(34,-106.5),'Texas':(31,-100),'Oklahoma':(35.5,-98),'Colorado':(39,-105),'Kansas':(38.5,-98.5),'Nebraska':(41.5,-100),'Utah':(39,-111.5),'Sonora':(29.5,-110.5),'Chihuahua':(28.5,-106.5),'Coahuila':(27.5,-102),'Durango':(25,-104.5),'Tamaulipas':(24,-98.5),'San Luis Potosí':(22.5,-100.5),'Zacatecas':(23,-103),'Sinaloa':(25,-107.5),'Baja California Sur':(25.5,-111.5),'Nuevo León':(25.5,-100)}
def rows(t):
    R=[]
    for s in ST:
        X=days(t,s); a=A[s]
        if len(X)<25: continue
        G=collections.defaultdict(list)
        for d in set(a)|set(X):
            if d.day==1 or (d.month,d.day)==(12,31): continue
            G[(d.month,d.day>15)].append((d.toordinal(),d in X))
        for k,v in G.items():
            n=len(v); h=sum(x for _,x in v)
            if h>=3 and n>=20:
                o=np.array([j for j,_ in v],float); la,lo=C[s]; e,lit=alt(local(o,lo,21),la,lo); m,_=alt(local(o,lo,27),la,lo); R.append(np.stack([o,np.array([x for _,x in v],float),np.full(n,h/n),e,m,lit],1))
    return np.concatenate(R)
def test(R,n=4000,seed=2):
    o,x,p,e,m,lit=R.T; ph=((o+1/6+7/24-EPO)/LM)%1; cy=np.floor((o+1/6+7/24-EPO)/LM).astype(int); rr=lambda k:x[k].sum()/p[k].sum()
    ev=(e>10)&(lit>.5); dk=e<0; mo=(m>10)&(e<0)&(lit>.5); no=(m<0)&(e<0)
    # expected phase profile of each class, for shifting: class as a function of phase only is not exact, so shift the outcome in phase inside each cycle
    w=p*(1-p); g=np.where(ev,lit*np.sin(np.radians(np.clip(e,0,90))),0); c=-np.cos(2*np.pi*ph); z=lambda f:((x-p)*(f-(f*w).sum()/w.sum())).sum()/np.sqrt((w*(f-(f*w).sum()/w.sum())**2).sum())
    # null: give whole cycles to other cycles' light curves at a random phase shift, light taken from a smooth table of phase and season
    pb=(ph*60).astype(int); mth=np.array([dt.date.fromordinal(int(q)).month for q in o]); T=np.zeros((13,60)); 
    for q in range(1,13):
        k=mth==q
        for b in range(60):
            kk=k&(pb==b); T[q,b]=g[kk].mean() if kk.any() else np.nan
        i=np.arange(60); v=np.isfinite(T[q]); T[q]=np.interp(i,i[v],T[q][v],period=60) if v.any() else 0
    r=np.random.default_rng(seed); u,iv=np.unique(cy,return_inverse=True); N=np.array([z(T[mth,((ph+r.random(len(u))[iv])%1*60).astype(int)]) for _ in range(n)]); z0=z(g); sd=N.std()
    return z0,z0/sd,(np.sum(N<=z(T[mth,pb]))+1)/(n+1),z(c),rr(ev),rr(dk),rr(mo),rr(no),int(x[ev].sum()),int(x[dk].sum())
if __name__=='__main__':
    S=['Scaphiopus couchii','Spea bombifrons','Spea multiplicata']; K=['Anaxyrus cognatus','Anaxyrus debilis','Incilius alvarius','Anaxyrus punctatus','Anaxyrus woodhousii','Anaxyrus speciosus','Gastrophryne olivacea']
    for g in [[s] for s in S]+[S]+[[k] for k in K]+[K]:
        q=test(np.concatenate([rows(t) for t in g])); print('%-34s evening light z %.2f (scaled %.2f) one-sided p %.4f | plain cosine z %.2f | against expected: moonlit evening %.2f (%d), dark evening %.2f (%d), Moon only after midnight %.2f, no Moon %.2f | ratio %.2f'%(('three spadefoots' if g==S else 'seven others' if g==K else g[0]),q[0],q[1],q[2],q[3],q[4],q[8],q[5],q[9],q[6],q[7],q[4]/q[5]))
