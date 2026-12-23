"""Is the scarlet snake effect only Florida? (a) photos inside and outside Florida, (b) each person against themself for both, (c) museum days by state"""
import sys; sys.argv=['x']; from forward import *; import pickle
sys.stdout.reconfigure(encoding='utf8')
fl=(la<30.9)&(la>24)&(lo>-87.6)&(lo<-79.8)&~((la>30.4)&(lo>-84)&(la>30.72)); X='Cemophora'; A=g==X
def go(n,m,Q=P):
    a=A&m; b=~A&m&np.isin(Q['st'],np.unique(Q['st'][a])); r=mh({k:v[a] for k,v in Q.items()},{k:v[b] for k,v in Q.items()},boot=1000); print('%-42s %.2f (%.2f-%.2f) share>=1 %.4f | %d lit %d dark'%(n,*r[:6]),flush=True)
go('photos, Florida',fl); go('photos, outside Florida',~fl)
W=np.load('who.npz'); s=np.argsort(W['id']); w=W['w'][s][np.searchsorted(W['id'][s],D['id'][k])]; Q=dict(P); Q['st']=w.astype(np.int64)*10+(mo-1)//3
go('each person against self, all',fl|~fl,Q); go('each person against self, Florida',fl,Q); go('each person against self, outside',~fl,Q)
Q2=dict(P); Q2['st']=w.astype(np.int64)*100+mo; go('person and month',fl|~fl,Q2)
