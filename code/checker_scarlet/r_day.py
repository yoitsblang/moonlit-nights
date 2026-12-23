import numpy as np,pandas as pd
import r_core as R
from r_eph import *
d=pd.read_pickle('east.pkl'); c=R.d
h=d.eventdate.dt.hour+d.eventdate.dt.minute/60
d=d[(h>=9)&(h<17)&(d.eventdate>=pd.Timestamp('2008-01-01'))&(d.eventdate.dt.hour*60+d.eventdate.dt.minute!=720)&(d.decimallongitude>-88)&(d.decimallatitude<36)].copy()
d['jd']=d.eventdate.values.astype('datetime64[s]').astype('int64')/86400+2440587.5+4/24
d['night']=np.floor(d.jd).astype(int); d['lmt']=(d.jd-.5+d.decimallongitude/360)%1*24
d['doy']=d.eventdate.dt.dayofyear; d['yr']=d.eventdate.dt.year; d['li']=np.floor((d.jd-2451550.09766)/29.530588861).astype(int)-R.L0
sa,ma,ill,ph,lux=state(d.jd.values,d.decimallatitude.values,d.decimallongitude.values)
ce=(d.genus=='Cemophora').values
r=np.random.default_rng(1); keep=ce|((r.random(len(d))<.15)); d=d[keep].reset_index(drop=True); ill=ill[keep]; ce=ce[keep]
d=d.assign(li=d.li.clip(0,R.NL-1)); R.d=d
print('daytime Cem',ce.sum())
R.run('DAYTIME 9-17h: phase lit>=.5 vs <.5',ce,~ce,np.where(ill>=.5,1,-1))
