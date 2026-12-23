"""bootstrap of whole nights for the within-night odds. usage: boot.py KEY SEED"""
from within import *
k,sd=sys.argv[1],int(sys.argv[2]); B=[t for t in TOAD if os.path.exists(f'times/{t}.csv') and t!='Anaxyrus woodhousii']; A=dict(spa=SPA,sna=SN,couchii=SPA[:1],glossy=SN[2:],bombi=SPA[1:2],multi=SPA[2:],hyps=SN[:1],rhino=SN[1:2])[k]
S=design(A,B); b=fit(S); N=np.array([s[2] for s in S]); u=np.unique(N); G={n:[s for s,q in zip(S,N) if q==n] for n in u}; r=np.random.default_rng(sd); D=[]
import time; t=time.time()
while time.time()-t<330 and len(D)<300: D.append(fit([s for n in r.choice(u,len(u)) for s in G[n]],b)[0])
D=np.array(D); print('%-8s odds x %.2f | redrawn nights %d: %.2f to %.2f, share at or above 1: %.3f'%(k,np.exp(b[0]),len(D),*np.exp(np.percentile(D,[2.5,97.5])),(D>=0).mean()),flush=True)
