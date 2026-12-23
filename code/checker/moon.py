# low-precision lunar/solar ephemeris (main Meeus/Brown terms), topocentric altitude
import numpy as np
R=np.pi/180
def sunlon(T):
    M=(357.5291+35999.0503*T)*R
    return (280.4665+36000.7698*T+(1.9146-0.0048*T)*np.sin(M)+0.020*np.sin(2*M))%360
def moon_ecl(T):
    Lp=218.3164477+481267.88123421*T
    D=(297.8501921+445267.1114034*T)*R; M=(357.5291092+35999.0502909*T)*R
    Mp=(134.9633964+477198.8675055*T)*R; F=(93.2720950+483202.0175233*T)*R
    s=np.sin
    lon=Lp+6.288774*s(Mp)+1.274027*s(2*D-Mp)+0.658314*s(2*D)+0.213618*s(2*Mp)-0.185116*s(M)-0.114332*s(2*F)\
      +0.058793*s(2*D-2*Mp)+0.057066*s(2*D-M-Mp)+0.053322*s(2*D+Mp)+0.045758*s(2*D-M)-0.040923*s(M-Mp)-0.034720*s(D)-0.030383*s(M+Mp)
    lat=5.128122*s(F)+0.280602*s(Mp+F)+0.277693*s(Mp-F)+0.173237*s(2*D-F)+0.055413*s(2*D-Mp+F)+0.046271*s(2*D-Mp-F)+0.032573*s(2*D+F)
    return lon%360,lat
def altaz(lon,lat,jd,glat,glon,par=0.9507):
    T=(jd-2451545.0)/36525; e=(23.4393-0.0130*T)*R
    l=lon*R;b=lat*R
    ra=np.arctan2(np.sin(l)*np.cos(e)-np.tan(b)*np.sin(e),np.cos(l))
    de=np.arcsin(np.sin(b)*np.cos(e)+np.cos(b)*np.sin(e)*np.sin(l))
    lst=(280.46061837+360.98564736629*(jd-2451545.0)+glon)*R
    a=np.arcsin(np.sin(glat*R)*np.sin(de)+np.cos(glat*R)*np.cos(de)*np.cos(lst-ra))/R
    return a-par*np.cos(a*R)
def moon(jd,glat,glon):
    """altitude(deg, no refraction), illuminated fraction, elongation 0-360 (0 new,180 full)"""
    T=(jd+60/86400-2451545.0)/36525
    lon,lat=moon_ecl(T); sl=sunlon(T)
    el=(lon-sl)%360
    ill=(1-np.cos(lat*R)*np.cos(el*R))/2
    return altaz(lon,lat,jd,glat,glon),ill,el
def fake_moon(jd,glat,glon,P,phase0=0.):
    """circular Moon on the ecliptic with synodic period P, true Sun"""
    T=(jd-2451545.0)/36525; sl=sunlon(T)
    el=(phase0+360*(jd-2451550.1)/P)%360
    return altaz((sl+el)%360,0*el,jd,glat,glon),(1-np.cos(el*R))/2,el
def jd_of_ord(o): return np.asarray(o)+1721424.5   # 0h UT of python ordinal
def jd_evening(o,glon,hour=21.): return jd_of_ord(o)+(hour-glon/15.)/24
