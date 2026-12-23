"""Within single nights: is species group A a smaller share of the sightings while the Moon is up? usage: within.py [names]
conditional logistic per night and 2x2 degree square, with the hour of the night (linear, squared) fitted together"""
import csv,sys,numpy as np,os,datetime as dt; from moonup import *; from scipy.optimize import minimize
def sunalt(jd,lat,lon):
    d=jd-2451545.0; g=np.radians(357.529+.98560028*d); L=np.radians(280.459+.98564736*d+1.915*np.sin(g)+.02*np.sin(2*g)); e=np.radians(23.439); ra=np.arctan2(np.cos(e)*np.sin(L),np.cos(L)); de=np.arcsin(np.sin(e)*np.sin(L)); h=np.radians((280.46061837+360.98564736629*d+lon)%360)-ra; p=np.radians(lat); return np.degrees(np.arcsin(np.sin(p)*np.sin(de)+np.cos(p)*np.cos(de)*np.cos(h)))
def load(t):
    O=[]
    for r in csv.DictReader(open(f'times/{t}.csv')):
        try:
            z=r['time']; a=dt.datetime.fromisoformat(r['date'][:19]) if len(r['date'])>=16 else None
            if a is None or not z or not r['lat']: continue
            off=0 if z.endswith('Z') else (1 if z[-6]=='+' else -1)*(int(z[-5:-3])+int(z[-2:])/60); 
            if z[0:8]=='00:00:00': continue
            O.append((a.toordinal()+1721424.5+(a.hour+a.minute/60+a.second/3600-off)/24,float(r['lat']),float(r['lon']),float(r['unc'] or 0)))
        except Exception: pass
    return np.array(O)
def prep(t):
    X=load(t); jd,la,lo,u=X.T; k=(la>14)&(la<45)&(lo<-94)&(lo>-125); jd,la,lo=jd[k],la[k],lo[k]; s=sunalt(jd,la,lo); m,lit=alt(jd,la,lo); ls=jd+lo/360; night=np.floor(ls).astype(int); hr=((ls-night)*24+12)%24; hr=np.where(hr<12,hr+24,hr)-12   # hours after local noon
    # hours since the end of twilight is close enough to hours after noon within a month; keep clock plus sun height
    q=s<-12; b=np.floor(hr*2).astype(int); key=np.stack([night,np.floor(la/2),np.floor(lo/2),b],1)[q]; _,i=np.unique(key,axis=0,return_index=True); j=np.nonzero(q)[0][i]; return np.stack([night[j],np.floor(la[j]/2)*1000+np.floor(lo[j]/2),hr[j],m[j],lit[j]],1)
def design(A,B):
    X=np.concatenate([prep(t) for t in A]+[prep(t) for t in B]); y=np.zeros(len(X)); y[:sum(len(prep(t)) for t in A)]=1; k=~((X[:,3]>=0)&(X[:,3]<5)); X,y=X[k],y[k]; up=((X[:,3]>=5)&(X[:,4]>.5)).astype(float); dim=((X[:,3]>=5)&(X[:,4]<=.5)).astype(float); h=X[:,2]-9.5; Z=np.stack([up,dim,h,h*h],1); _,g=np.unique(X[:,0]*1e6+X[:,1],return_inverse=True); o=np.argsort(g,kind='stable'); Z,y,g,n=Z[o],y[o],g[o],X[o,0]; S=[]
    e=np.nonzero(np.diff(g))[0]+1
    for a,b in zip(np.r_[0,e],np.r_[e,len(g)]):
        if 0<y[a:b].sum()<b-a and b-a<=60: S.append((Z[a:b],y[a:b],n[a]))
    return S
def nll(b,S):
    L=0;
    for Z,y,_ in S:
        w=Z@b; w=w-w.mean(); m=int(y.sum()); n=len(y)
        if m>n-m: y=1-y; w=-w; m=n-m
        e=np.zeros(m+1); e[0]=1
        for x in np.exp(w): e[1:]+=x*e[:-1]
        L-=(w*y).sum()-np.log(e[m])
    return L
def fit(S,x0=None): return minimize(nll,np.zeros(4) if x0 is None else x0,args=(S,),method='BFGS',options=dict(gtol=1e-3)).x
def report(nm,A,B,J=25):
    S=design(A,B); b=fit(S); r=np.random.default_rng(3); N=np.unique([s[2] for s in S]); f=dict(zip(N,r.integers(0,J,len(N)))); D=np.array([fit([s for s in S if f[s[2]]!=j],b) for j in range(J)]); se=np.sqrt((J-1)/J*((D-D.mean(0))**2).sum(0)); both=sum(1 for Z,y,_ in S if 0<Z[:,0].sum()<len(y))
    from scipy.stats import norm
    print('%-34s nights %d (with Moon up and down %d) sightings %d | Moon up: odds x %.2f (%.2f to %.2f) z %.2f one-sided p %.4f | thin Moon up x %.2f z %.1f | hour %.2f'%(nm,len(S),both,sum(len(s[1]) for s in S),np.exp(b[0]),np.exp(b[0]-1.96*se[0]),np.exp(b[0]+1.96*se[0]),b[0]/se[0],norm.cdf(b[0]/se[0]),np.exp(b[1]),b[1]/se[1],b[2]),flush=True)
SPA=['Scaphiopus couchii','Spea bombifrons','Spea multiplicata']; TOAD=['Anaxyrus cognatus','Anaxyrus debilis','Incilius alvarius','Anaxyrus punctatus','Anaxyrus speciosus','Gastrophryne olivacea','Anaxyrus woodhousii']; SN=['Hypsiglena','Rhinocheilus lecontei','Arizona elegans']
