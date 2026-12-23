import numpy as np
D=np.pi/180
# Meeus ch.47 main periodic terms: D,M,M',F, coefL(1e-6 deg), coefR(1e-3 km)
LT=np.array([[0,0,1,0,6288774,-20905355],[2,0,-1,0,1274027,-3699111],[2,0,0,0,658314,-2955968],[0,0,2,0,213618,-569925],
[0,1,0,0,-185116,48888],[0,0,0,2,-114332,-3149],[2,0,-2,0,58793,246158],[2,-1,-1,0,57066,-152138],[2,0,1,0,53322,-170733],
[2,-1,0,0,45758,-204586],[0,1,-1,0,-40923,-129620],[1,0,0,0,-34720,108743],[0,1,1,0,-30383,104755],[2,0,0,-2,15327,10321],
[0,0,1,2,-12528,0],[0,0,1,-2,10980,79661],[4,0,-1,0,10675,-34782],[0,0,3,0,10034,-23210],[4,0,-2,0,8548,-21636],[2,1,-1,0,-7888,24208]],float)
BT=np.array([[0,0,0,1,5128122],[0,0,1,1,280602],[0,0,1,-1,277693],[2,0,0,-1,173237],[2,0,-1,1,55413],[2,0,-1,-1,46271],[2,0,0,1,32573],
[0,0,2,1,17198],[2,0,1,-1,9266],[0,0,2,-1,8822],[2,-1,0,-1,8216],[2,0,-2,-1,4324],[2,0,1,1,4200]],float)
def moon_ecl(jd):
    T=(jd+70/86400-2451545)/36525
    Lp=218.3164477+481267.88123421*T; Dm=297.8501921+445267.1114034*T; M=357.5291092+35999.0502909*T
    Mp=134.9633964+477198.8675055*T+0.0087414*T*T; F=93.2720950+483202.0175233*T
    L=0;R=0;B=0
    for d,m,mp,f,cl,cr in LT:
        a=(d*Dm+m*M+mp*Mp+f*F)*D; L=L+cl*np.sin(a); R=R+cr*np.cos(a)
    for d,m,mp,f,cb in BT:
        B=B+cb*np.sin((d*Dm+m*M+mp*Mp+f*F)*D)
    return (Lp+L*1e-6)%360, B*1e-6, 385000.56+R*1e-3
def sun_ecl(jd):
    T=(jd+70/86400-2451545)/36525
    L0=280.46646+36000.76983*T; M=(357.52911+35999.05029*T)*D
    C=(1.914602-0.004817*T)*np.sin(M)+0.019993*np.sin(2*M)+0.000289*np.sin(3*M)
    return (L0+C-0.00569)%360
def altaz(jd,lam,bet,lat,lon):
    T=(jd-2451545)/36525; e=(23.43929-0.0130042*T)*D
    l=lam*D;b=bet*D
    ra=np.arctan2(np.sin(l)*np.cos(e)-np.tan(b)*np.sin(e),np.cos(l)); dec=np.arcsin(np.sin(b)*np.cos(e)+np.cos(b)*np.sin(e)*np.sin(l))
    gmst=280.46061837+360.98564736629*(jd-2451545)+0.000387933*T*T
    H=(gmst+lon)*D-ra
    alt=np.arcsin(np.sin(lat*D)*np.sin(dec)+np.cos(lat*D)*np.cos(dec)*np.cos(H))
    return alt/D
def state(jd,lat,lon):
    lm,bm,r=moon_ecl(jd); ls=sun_ecl(jd)
    sa=altaz(jd,ls,0*ls,lat,lon)
    ma=altaz(jd,lm,bm,lat,lon); ma=ma-np.degrees(np.arcsin(6378.14/r))*np.cos(ma*D)
    el=np.degrees(np.arccos(np.clip(np.cos(bm*D)*np.cos((lm-ls)*D),-1,1)))
    ill=(1-np.cos(el*D))/2  # ~ illuminated fraction
    phase=(lm-ls)%360
    a=180-el
    # relative moonlight at ground, full moon at zenith=1 : phase law (Krisciunas-Schaefer) * sin(alt) * extinction
    flux=10**(-0.4*(0.026*a+4e-9*a**4)); s=np.sin(np.clip(ma,0,90)*D)
    X=1/(np.maximum(s,0)+0.025*np.exp(-11*np.maximum(s,0)))
    lux=np.where(ma>0,flux*s*10**(-0.4*0.2*(X-1)),0)
    return sa,ma,ill,phase,lux
def jd(s): return np.datetime64(s,'s').astype('int64')/86400+2440587.5
if __name__=='__main__':
    print('Meeus 1992-04-12 want 133.1627 -3.2291 368409.7',moon_ecl(jd('1992-04-12T00:00:00')-70/86400))
    for s,k in [('2018-01-31T13:30','tot lunar'),('2019-01-21T05:12','tot lunar'),('2021-05-26T11:19','tot lunar'),('2022-05-16T04:11','tot lunar'),('2022-11-08T10:59','tot lunar'),('2025-03-14T06:59','tot lunar')]:
        lm,bm,r=moon_ecl(jd(s)); print(k,s,'phase',round(float((lm-sun_ecl(jd(s)))%360),2),'lat',round(float(bm),2))
    for s,la,lo in [('2017-08-21T18:25:30',36.97,-87.67),('2024-04-08T18:17:15',25.29,-104.14)]:
        q=state(jd(s),la,lo); print('solar ecl: sun alt, moon alt (topocentric) must agree',s,[round(float(x),2) for x in q[:2]],'phase',round(float(q[3]),2))
    # equinox noon check, Miami sunset 2024-06-21 20:15 EDT
    q=state(jd('2024-06-22T00:15:00'),25.76,-80.19); print('Miami sunset 21 Jun 2024 20:15 EDT, sun alt should be -0.8:',round(float(q[0]),2))
