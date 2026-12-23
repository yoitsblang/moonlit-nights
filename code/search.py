"""usage: search.py group... -> res_<group>.pkl"""
import sys; sys.path.insert(0,'F:/MoonLife'); from moon import *
LUN=(LM,LM/2); WR=[24.0,25.3,26.6,27.7,31.7,33.1,34.6,36.0]; WR2=[12.0,12.65,13.3,13.85]; W=LM
ix={P:np.nonzero(abs(F-1/P)<=.75/ND)[0] for P in list(LUN)+WR+WR2}; FI={P:np.linspace(1/P-.5/ND,1/P+.5/ND,5) for P in ix}
def shifted(n,G,r,k=200):
    """null: every stretch of one Moon cycle gets its own random circular shift, own data and expectation together"""
    d,e=series(n,G); L=int(round(LM)); m=ND//L; o=[]
    for _ in range(k):
        j=np.concatenate([i*L+(np.arange(L)+r.integers(L))%L for i in range(m)]); a,_=scan(d[j],e[j],T[:m*L],FI[LM]); b,_=scan(d[j],e[j],T[:m*L],FI[LM/2]); o.append((a.max(),b.max()))
    return np.array(o)
def run(g):
    s=S[g]; G=load(s['id']); R=[]; r=np.random.default_rng(7)
    if G is None: return
    for tid,nm,cm,ct,anc in s['sp']:
        n=load(tid)
        if n is None or n.sum()<300: continue
        d,e=series(n,G); P,phi=scan(d,e); i=int(P.argmax()); q=lambda per:float(scan(d,e,T,FI[per])[0].max())
        o=dict(id=tid,name=nm,common=cm,n=int(n.sum()),best=float(PER[i]),Sbest=float(P.max()),phi=phi,moon=q(LM),half=q(LM/2),wrong={p:q(p) for p in WR+WR2},share=float(n.sum()/G.sum()))
        if max(o['moon'],o['half'])>=8:
            z=shifted(n,G,r); o['null']=(float(z[:,0].max()),float(z[:,1].max())); o['prof']=amp(d,e,LM); h=ND//2; o['halves']=[float(scan(np.where(k,d,0),np.where(k,e,0),T,np.array([1/(LM if o['moon']>=o['half'] else LM/2)]))[0][0]) for k in (T<h,T>=h)]
        R.append(o)
    pickle.dump(R,open(f'res_{g}.pkl','wb')); w=[max(sum(x['wrong'][p]>=t for x in R) for p in WR+WR2) for t in (6,8,10,15)]; print(g,'species',len(R),'Moon or half >=6,8,10,15:',[sum(max(x['moon'],x['half'])>=t for x in R) for t in (6,8,10,15)],'worst single wrong period',w,flush=True); return R
if __name__=='__main__':
    for g in sys.argv[1:]:
        R=run(g)
        if R:
            for o in sorted(R,key=lambda o:-max(o['moon'],o['half']))[:22]:
                if max(o['moon'],o['half'])<8: break
                print('  %s (%s) n %d | Moon %.0f half %.0f | best period %.2f S %.0f | null max %s | halves %s | phi %.1f | by tenth of cycle from new Moon %s'%(o['name'],o['common'],o['n'],o['moon'],o['half'],o['best'],o['Sbest'],[round(x) for x in o['null']],[round(x) for x in o['halves']],o['phi'],' '.join('%.2f'%x for x in o['prof'])))
