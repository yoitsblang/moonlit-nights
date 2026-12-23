"""Sightings screen. usage: sscreen.py PART OF PERIOD(0=real) genus|sp -> ss_<level>_<period>_<part>.pkl"""
import sys,pickle; PART,OF,PER=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); LV=sys.argv[4]; sys.argv=['x']
import numpy as np; from forward import *; import forward as F
if PER:
    q=np.round((o-730000)*(29.530588/PER-1)); jm=jd+q
    for a in range(0,len(jd),500000): en[a:a+500000],ln[a:a+500000]=alt(jm[a:a+500000],la[a:a+500000],lo[a:a+500000])
    F.P=P=dict(st=st,cy=np.floor((o-730000)/PER).astype(int),lit=(en>10)&(ln>.5),dark=en<0)
lab=g
c=collections.Counter(lab[P['lit']|P['dark']]); G=sorted([x for x,v in c.items() if v>=150 and x]); R={}
for x in G[PART::OF]:
    A=lab==x; s=np.isin(st,np.unique(st[A])); a={k:v[A] for k,v in P.items()}; b={k:v[~A&s] for k,v in P.items()}
    try: r=mh(a,b,boot=500)
    except Exception as e: print(x,e); continue
    R[x]=(*r,(np.log(r[2])-np.log(r[1]))/3.92 if r[1]>0 else np.nan)
pickle.dump(R,open(f'ss_{LV}_{PER:g}_{PART}.pkl','wb')); print('DONE',len(R))
