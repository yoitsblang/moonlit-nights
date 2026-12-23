"""Night snakes by season: moonlit against dark evenings."""
src=open('dose2.py',encoding='utf8').read(); src=src[:src.index('B=[-1')]; exec(src)
L,A=G['all six night snakes']; ge.A=A; ge.ST=list(A); ge.C=C; R=np.concatenate([ge.rows(t) for t in L]); o,x,p,e,m,lit=R.T; mo=np.array([dt.date.fromordinal(int(q)).month for q in o]); ev=(e>10)&(lit>.5); dk=e<0; cy=np.floor((o+.458-gt.EPO)/gt.LM).astype(int); u,iv=np.unique(cy,return_inverse=True); r=np.random.default_rng(3); W=r.multinomial(len(u),np.ones(len(u))/len(u),1000)
for n,ms in (('March',[3]),('April',[4]),('May',[5]),('June',[6]),('July',[7]),('August',[8]),('September',[9]),('October to February',[10,11,12,1,2]),('April to September',[4,5,6,7,8,9]),('October to March',[10,11,12,1,2,3])):
    k=np.isin(mo,ms); X=[np.bincount(iv,q*j*k,len(u)) for q,j in ((x,ev),(p,ev),(x,dk),(p,dk))]; z=(W@X[0])/(W@X[1])/((W@X[2])/(W@X[3])); print('%-20s %.2f (%.2f to %.2f) | %d moonlit, %d dark finds'%(n,X[0].sum()/X[1].sum()/(X[2].sum()/X[3].sum()),*np.nanpercentile(z,[2.5,97.5]),X[0].sum(),X[2].sum()))
print('finds in all',int(x.sum()),{t:int(ge.rows(t)[:,1].sum()) for t in L})
