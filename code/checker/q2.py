from core import *
A,I,E=moongrid(); cls=classes(A,I)
R_=np.pi/180
def fit(sp,cols,effort=True,**kw):
    s,d,st,y,o,_=stack(sp,effort,**kw)
    X=design(None,o,d,effort,[c[s,d]*1. for c in cols]); b,V,H=condfit(X,y,st,LUN[d]); return b,np.sqrt(np.diag(V)),y,s,d
print("bright (>50% lit) UP>=10  vs bright but BELOW horizon at 21h (late riser); each relative to dark-half Moon below horizon; plus joint illum+up; harmonics")
up=A>=10; low=A<=0; br=I>.5
c4=[br&up, br&low, (~br)&(A>0), br&~up&~low]
for nm,sp in G.items():
    b,se,y,s,d=fit(sp,c4)
    print(f"{nm:18s} bright-up {np.exp(b[0]):.2f}({b[0]/se[0]:+.1f}) bright-down {np.exp(b[1]):.2f}({b[1]/se[1]:+.1f}) crescent-up {np.exp(b[2]):.2f}({b[2]/se[2]:+.1f})",end=' | ')
    b,se,*_=fit(sp,[I,I*np.clip(np.sin(A*R_),0,1)**.5])
    print(f"joint: illum {b[0]:+.2f}({b[0]/se[0]:+.1f}) illum*up {b[1]:+.2f}({b[1]/se[1]:+.1f})",end=' | ')
    b,se,*_=fit(sp,[-np.cos(E*R_),np.sin(E*R_)])
    print(f"harm: full {b[0]:+.2f}({b[0]/se[0]:+.1f}) waxing {b[1]:+.2f}({b[1]/se[1]:+.1f}) trough at elong {np.degrees(np.arctan2(-b[1],b[0])) :.0f}+?")
print('\nrelative catch by phase octant (elong 0=new,90=FQ,180=full,270=LQ), relative to mean, effort-adjusted')
oc=(((E+22.5)%360)//45).astype(int)
for nm,sp in G.items():
    b,se,*_=fit(sp,[oc==k for k in range(1,8)])
    v=np.exp(np.r_[0,b[:7]]); v/=v.mean(); print(f"{nm:18s}",' '.join('%.2f'%x for x in v), ' typical se %.2f'%se[:7].mean())
print('\nlag scan: Moon class of evening (date+k), ratio(z)')
for nm,sp in G.items():
    print(f"{nm:18s}",end='')
    for k in range(-6,7):
        a,i,_=moongrid(dayshift=k); r=ratio(sp,classes(a,i)); print(f" {k:+d}:{r[0]:.2f}({r[2]:+.1f})",end='')
    print()
print('\nhour scan')
for nm,sp in G.items():
    print(f"{nm:18s}",end='')
    for h in (18,19,20,21,22,23,24,26,28):
        a,i,_=moongrid(hour=h); r=ratio(sp,classes(a,i)); print(f" {h}h:{r[0]:.2f}({r[2]:+.1f})",end='')
    print()
