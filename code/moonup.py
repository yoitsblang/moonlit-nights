"""Moon height and lit share, simple series good to about a degree. alt(jd, lat, lon_east)"""
import numpy as np
def moon(jd):
    d=jd-2451545.0; r=np.radians; L=218.316+13.176396*d; M=134.963+13.064993*d; F=93.272+13.229350*d; D=297.850+12.190749*d; Ms=357.529+.98560028*d
    lo=L+6.289*np.sin(r(M))+1.274*np.sin(r(2*D-M))+.658*np.sin(r(2*D))+.214*np.sin(r(2*M))-.186*np.sin(r(Ms)); la=5.128*np.sin(r(F))+.28*np.sin(r(M+F))+.28*np.sin(r(M-F)); e=r(23.439)
    x,y=r(lo),r(la); ra=np.arctan2(np.sin(x)*np.cos(e)-np.tan(y)*np.sin(e),np.cos(x)); de=np.arcsin(np.sin(y)*np.cos(e)+np.cos(y)*np.sin(e)*np.sin(x)); sun=280.460+.98564736*d+1.915*np.sin(r(Ms)); lit=(1-np.cos(r(lo-sun))*np.cos(y))/2; return ra,de,lit
def alt(jd,lat,lon):
    ra,de,lit=moon(jd); st=np.radians((280.46061837+360.98564736629*(jd-2451545.0)+lon)%360); h=st-ra; p=np.radians(lat); return np.degrees(np.arcsin(np.sin(p)*np.sin(de)+np.cos(p)*np.cos(de)*np.cos(h))),lit
def local(ordinal,lon,hour): return ordinal+1721424.5+(hour-lon/15)/24
if __name__=='__main__':
    # check against Horizons: Tucson 2024-07-20 03:00 UT and 2024-08-05 06:00 UT
    for jd in (2460511.625,2460527.75): print(jd,[round(float(v),2) for v in alt(np.array(jd),32.2,-110.9)])
