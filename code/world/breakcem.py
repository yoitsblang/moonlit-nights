"""Try to break the scarlet snake (and the glossy snake family) as RULES.md says. usage: breakcem.py GENUS"""
import sys; X=sys.argv[1]; sys.argv=['x']; from forward import *; import forward as F
def go(name,m,b=None):
    A=(g==X)&m; B=(g!=X)&m if b is None else b&m; s=np.isin(st,np.unique(st[A])); r=mh(sub(A),sub(B&s),boot=600); print('  %-34s %.2f (%.2f-%.2f) p %.4f | %d lit %d dark'%(name,*r[:6]),flush=True)
al=np.ones(len(jd),bool); yr=np.array([dt.date.fromordinal(int(q)).year for q in np.unique(o)])[np.unique(o,return_inverse=True)[1]]
print(X); go('as is',al); go('April to September',(mo>=4)&(mo<=9)); go('to 2019',yr<=2019); go('from 2020',yr>=2020)
key=np.stack([np.unique(g,return_inverse=True)[1],np.floor(la*10).astype(int),np.floor(lo*10).astype(int),o],1); u=np.zeros(len(jd),bool); u[np.unique(key,axis=0,return_index=True)[1]]=1; go('one per 10 km and evening',u)
SN='Pantherophis Nerodia Agkistrodon Crotalus Lampropeltis Coluber Thamnophis Storeria Diadophis Heterodon Opheodrys Micrurus Farancia Sistrurus Tantilla Virginia Haldea Masticophis Pituophis Regina Liodytes Carphophis'.split(); go('against snakes only',al,np.isin(g,SN))
near=np.isin(st,np.unique(st[g==X])); c=collections.Counter(g[near&(P['lit']|P['dark'])]); 
for x,n in c.most_common(9):
    if x!=X: go('against '+x+' (%d)'%n,al,g==x)
