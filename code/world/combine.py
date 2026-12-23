import pickle,glob,numpy as np
from math import erf,sqrt
M={str(k):v for k,v in pickle.load(open('r2_genus_Squamata.pkl','rb')).items() if v}
def L(P): R={}; [R.update(pickle.load(open(f,'rb'))) for f in glob.glob(f'ss_genus_{P}_*.pkl')]; return {k:(v[0],v[1],v[2],np.log(v[0])/v[8] if v[8]>0 else 0,v[4],v[5]) for k,v in R.items() if v[0]>0 and np.isfinite(v[8])}
def bh(R):
    p=np.array([1-erf(abs(v[3])/sqrt(2)) for v in R.values()]); s=np.sort(p); ok=np.where(s<=.05*np.arange(1,len(s)+1)/len(s))[0]; c=s[ok[-1]] if len(ok) else -1; return [k for k,q in zip(R,p) if q<=c]
R=L('0'); S=bh(R); print(len(R),'genera, step 1',len(S))
for P in ('25.3','27.7','31.7','34.6'): F=L(P); print('  made-up',P,'step 1:',len(bh(F)),'of',len(F),bh(F))
D=[]
for k in sorted(S,key=lambda k:R[k][0]):
    v=R[k]; m=M.get(k); pm=None if not m else .5*(1+erf((m[3] if v[0]<1 else -m[3])/sqrt(2))); D.append(k if m and pm<.05 else None); print('  %-16s sightings %.2f (%.2f-%.2f) z %.1f, %d lit %d dark | museum %s'%(k,*v,('%.2f (%.2f-%.2f) p %.4f %s'%(*m[:3],pm,'CONFIRMED' if pm<.05 else '')) if m else 'too few'))
print('confirmed',[d for d in D if d]); c=[(R[k][3],M[k][3]) for k in R if k in M]; a=np.array([(np.log(R[k][0]),np.log(M[k][0])) for k in R if k in M]); print('genera in both',len(a),'correlation of the two log ratios %.2f'%np.corrcoef(a.T)[0,1]); from scipy.stats import spearmanr; print(spearmanr(*a.T))
