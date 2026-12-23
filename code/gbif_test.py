"""Moon test on museum specimens. usage: gbif_test.py"""
import json,glob,numpy as np,collections,datetime as dt,sys
LM=29.530588; EPO=dt.date(2000,1,6).toordinal()+18.23/24
ST=[f[len('gbif\\Anura_'):-5] for f in glob.glob('gbif\\Anura_*.json')]
def days(t,s):
    try: D=json.load(open(f'gbif/{t}_{s}.json'))
    except FileNotFoundError: return {}
    o={}
    for k,c in D.items():
        if len(k)==10 and k[4]=='-' and k[7]=='-':
            y,m,d=map(int,k.split('-'))
            if 1900<=y<=2025:
                try: o[dt.date(y,m,d)]=c
                except ValueError: pass
    return o
A={s:days('Anura',s) for s in ST}
def table(t,skip1=True):
    """rows: day number, seen 0/1, expected share (state x half-month, season as collected)"""
    R=[]
    for s in ST:
        X=days(t,s); a=A[s]
        if len(X)<25: continue
        G=collections.defaultdict(list)
        for d in set(a)|set(X):
            if skip1 and (d.day==1 or (d.month,d.day)==(12,31)): continue
            G[(d.month,d.day>15)].append((d.toordinal(),d in X))
        for k,v in G.items():
            n=len(v); h=sum(x for _,x in v)
            if h<3 or n<20: continue
            R+=[(j+7/24+22/24-.0,x,h/n) for j,x in v]   # about 22 h local, UTC-7
    return np.array(sorted(R),float) if R else np.zeros((0,3))
def stat(R,ph): c=-np.cos(2*np.pi*ph); s=np.sin(2*np.pi*ph); r=R[:,1]-R[:,2]; w=R[:,2]*(1-R[:,2]); c=c-(c*w).sum()/w.sum(); s=s-(s*w).sum()/w.sum(); return (r*c).sum()/np.sqrt((w*c*c).sum()),(r*s).sum()/np.sqrt((w*s*s).sum())
def run(R,n=5000,seed=1):
    ph=((R[:,0]-EPO)/LM)%1; cy=np.floor((R[:,0]-EPO)/LM).astype(int); z,zs=stat(R,ph); u,iv=np.unique(cy,return_inverse=True); r=np.random.default_rng(seed); N=[stat(R,(ph+r.random(len(u))[iv])%1)[0] for _ in range(n)]
    f=abs(ph-.5)<.15; nw=np.minimum(ph,1-ph)<.15; q=lambda k:R[k,1].sum()/R[k,2].sum(); return z,zs,(np.sum(np.array(N)<=z)+1)/(n+1),q(f),q(nw),int(R[f,1].sum()),int(R[nw,1].sum()),ph
if __name__=='__main__':
    print('states',ST,'| frog days',sum(map(len,A.values())))
    for grp in (['Scaphiopus couchii'],['Spea bombifrons'],['Spea multiplicata'],['Scaphiopus couchii','Spea bombifrons','Spea multiplicata'],['Anaxyrus cognatus'],['Anaxyrus debilis'],['Incilius alvarius'],['Anaxyrus punctatus'],['Anaxyrus woodhousii'],['Anaxyrus speciosus'],['Gastrophryne olivacea']):
        T=[table(t) for t in grp]; R=np.concatenate(T)
        if len(R)<200: print(grp,'too few',len(R)); continue
        z,zs,p,f,n,nf,nn,ph=run(R); b=(ph*10).astype(int); print(' + '.join(grp),'| spadefoot days' if 'p' in grp[0][:3] else '| days',int(R[:,1].sum()),'of',len(R),'| z at full Moon %.2f (side %.2f) one-sided p %.4f | near full %.2f (%d), near new %.2f (%d), ratio %.2f'%(z,zs,p,f,nf,n,nn,f/n),[round(R[b==k,1].sum()/R[b==k,2].sum(),2) for k in range(10)])
