from r_core import *
from r_eph import state
import time; t0=time.time()
C=cem&dk; O=oth&dk; S=snk&dk
ci=np.where(C)[0]
def nb_lists(ctrl,km=150,dd=20,hh=1.0):
    ki=np.where(ctrl)[0]; A={c:d[c].values for c in('decimallatitude','decimallongitude','doy','lmt')}; L=[]
    for i in ci:
        dy=(A['decimallatitude'][ki]-A['decimallatitude'][i])*111.2; dx=(A['decimallongitude'][ki]-A['decimallongitude'][i])*111.2*np.cos(np.radians(A['decimallatitude'][i]))
        q=np.abs(A['doy'][ki]-A['doy'][i]);q=np.minimum(q,365-q); h=np.abs(A['lmt'][ki]-A['lmt'][i]);h=np.minimum(h,24-h)
        L.append(ki[(dx*dx+dy*dy<km*km)&(q<=dd)&(h<=hh)])
    return L
L=nb_lists(O); flat=np.concatenate(L); own=np.repeat(np.arange(len(ci)),[len(x) for x in L])
def orr(e):
    b=np.bincount(own,weights=e[flat]==1,minlength=len(ci)); k=np.bincount(own,weights=e[flat]==-1,minlength=len(ci)); n=b+k; ok=n>0; x=e[ci]
    return ((x==1)*k/np.where(ok,n,1))[ok].sum()/((x==-1)*b/np.where(ok,n,1))[ok].sum()
e=classify(d); print('real Moon OR',round(orr(e),3))
# invented Moons: circular moon on celestial equator with any period
nt=d.night.values; lmt=d.lmt.values; lat=d.decimallatitude.values
frac=d.night.values+((lmt-12)%24)/24.0
def fake(P,ph0,t0=2451550.1):
    ph=2*np.pi*(((frac-t0)/P+ph0)%1); H=np.radians((lmt-12)*15)-ph
    alt=np.degrees(np.arcsin(np.cos(np.radians(lat))*np.cos(H))); ill=(1-np.cos(ph))/2
    f=np.zeros(len(d),int); f[(ill>=.5)&(alt>=10)]=1; f[alt<0]=-1; return f
print('toy Moon with the true period OR',round(orr(fake(29.530589,0)),3))
rng=np.random.default_rng(11); res=[]
Ps=[P for P in rng.uniform(17,60,900) if abs(P-29.53)>1.0 and abs(P-59.06)>3][:600]
for P in Ps: res.append(orr(fake(P,rng.random())))
res=np.log(res); real=np.log(orr(fake(29.530589,0)))
print('600 invented cycles: mean logOR %.3f sd %.3f min OR %.2f max OR %.2f; as low as real: %d ; two-sided |z| real=%.1f'%(res.mean(),res.std(),np.exp(res.min()),np.exp(res.max()),(res<=np.log(orr(e))).sum(),(np.log(orr(e))-res.mean())/res.std()))
near=np.arange(27,32.6,0.25); print('scan near true period:',{float(P):round(orr(fake(P,0,t0=2460000+ (2451550.1-2460000)%29.530589)),2) for P in near})
# --- which calendar shift: exposures at date+k
ks=range(-14,15,2); out={}
for k in ks:
    sa,ma,ill,ph,lux=state(d.jd.values+k,lat,d.decimallongitude.values); q=np.zeros(len(d),int); q[(ill>=.5)&(ma>=10)]=1;q[ma<0]=-1; out[k]=round(orr(q),2)
print('Moon taken from k days later',out)
# --- dose
print('--- dose, all vs Moon down (same strata)')
lux=d.lux.values; ma=d.moon.values; ill=d.ill.values
up=ma>0; qs=np.quantile(lux[O&up],[.25,.5,.75]); print('relative light quartile edges (full Moon overhead=~0.83)',np.round(qs,3))
def dose(name,m,ctrl=O):
    f=np.zeros(len(d),int); f[ma<0]=-1; f[m]=1; return run(name,C,ctrl,f,nb=500)
eg=[0,*qs,9]
for a in range(4): dose(f'light quartile {a+1}',up&(lux>eg[a])&(lux<=eg[a+1]))
for a,b in((0,.25),(.25,.5),(.5,.75),(.75,.95),(.95,1.01)): dose(f'Moon alt>=10, lit {a}-{b}',(ma>=10)&(ill>=a)&(ill<b))
for a,b in((0,20),(20,40),(40,90)): dose(f'lit>=.5, altitude {a}-{b}',(ill>=.5)&(ma>=a)&(ma<b))
# conditional logistic slope on light^? (score & Newton), cluster bootstrap over case lunations; light in units of 0.1, and rank
def clog(x,B=400,sub=None):
    cs=np.arange(len(ci)) if sub is None else sub
    xs=[x[L[c]] for c in cs]; xc=x[ci[cs]]; li=d.li.values[ci[cs]]; keep=[n for n in range(len(cs)) if len(xs[n])>0]
    def fit(w):
        b=0.
        for _ in range(12):
            U=0;I=0
            for n in keep:
                if w[n]==0: continue
                p=np.exp(b*xs[n]); p0=np.exp(b*xc[n]); s=p.sum()+p0; m=(p@xs[n]+p0*xc[n])/s; v=(p@(xs[n]**2)+p0*xc[n]**2)/s-m*m; U+=w[n]*(xc[n]-m); I+=w[n]*v
            st=U/I; b+=st
            if abs(st)<1e-5: break
        return b
    b=fit(np.ones(len(cs))); r=np.random.default_rng(2)
    bs=[fit(r.multinomial(NL,np.ones(NL)/NL)[li]) for _ in range(B)]; return b,np.percentile(bs,[2.5,97.5]),b/np.std(bs)
s=np.sqrt(lux)
b,cii,z=clog(s,B=40); print('slope on sqrt(light) all: b=%.2f CI %s z=%.1f'%(b,np.round(cii,2),z))
print('t',time.time()-t0)
