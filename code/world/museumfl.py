"""Museum days of the scarlet snake by state: Florida against the rest"""
import sys; sys.argv=['x','genus']; from screen2 import *; sys.stdout.reconfigure(encoding='utf8')
gn,o,REG=tables('Squamata'); k=int(np.where(gn=='Cemophora')[0][0]); v=o[k]; print('regions',[(REG[j][1],int(x.sum())) for x,p,j in v])
def sub(f): u={k:[z for z in v if f(REG[z[2]][1])]}; return moon(u,REG)[k]
for n,f in (('all',lambda r:True),('Florida',lambda r:'lorida' in r),('outside Florida',lambda r:'lorida' not in r)): print(n,['%.3f'%q if isinstance(q,float) else q for q in ratio(sub(f))])
