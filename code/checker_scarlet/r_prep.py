import numpy as np, pandas as pd
from r_eph import *
from zoneinfo import ZoneInfo
d=pd.read_pickle('east.pkl')
sec=d.eventdate.dt.hour*3600+d.eventdate.dt.minute*60+d.eventdate.dt.second
print('share with 00:00:00: Cem %.3f, other %.3f'%((sec[d.genus=='Cemophora']==0).mean(),(sec[d.genus!='Cemophora']==0).mean()))
d['sec']=sec
# area: 0.5deg cells within 1 cell of any Cemophora record
c=d[d.genus=='Cemophora']; occ=set()
for a,b in zip((c.decimallatitude//0.5).astype(int),(c.decimallongitude//0.5).astype(int)):
    for i in(-1,0,1):
        for j in(-1,0,1): occ.add((a+i)*10000+(b+j))
key=(d.decimallatitude//0.5).astype(int)*10000+(d.decimallongitude//0.5).astype(int)
d=d[key.isin(occ)&(d.sec>0)&(d.sec!=43200)&(d.eventdate>=pd.Timestamp('2008-01-01'))].copy()
la=d.decimallatitude.values; lo=d.decimallongitude.values
cen=lo<-85.0
gab=(la>30.7)&(la<35)&(lo>-85.6)&(lo>-85.0-0.6*np.clip((la-32.3)/2.7,0,1)); tn=(la>=35)&(la<36.6)&(lo>-85.3); ky=(la>=36.6)&(la<38.2)&(lo>-85.9); ind=(la>=38.2)&(la<41.5)&(lo>-87.5)
cen&=~(gab|tn|ky|ind)
NY=ZoneInfo('America/New_York');CH=ZoneInfo('America/Chicago')
ev=d.eventdate
u=np.empty(len(d),'datetime64[ns]')
for m,z in((cen,CH),(~cen,NY)):
    x=ev[m].dt.tz_localize(z,ambiguous=np.ones(m.sum(),bool),nonexistent='shift_forward').dt.tz_convert('UTC').dt.tz_localize(None)
    u[m]=x.values.astype('datetime64[ns]')
d['jd']=u.astype('datetime64[s]').astype('int64')/86400+2440587.5
sa,ma,ill,ph,lux=state(d.jd.values,la,lo)
d['sun']=sa;d['moon']=ma;d['ill']=ill;d['ph']=ph;d['lux']=lux
print('all in area',len(d),'Cem',(d.genus=='Cemophora').sum())
d=d[(d.sun<-6)].copy()
# hours since sunset approx: solar hour angle from midnight
lst=(d.jd.values-0.5+d.decimallongitude.values/360)%1*24   # local mean solar time
d['lmt']=lst
night=np.floor(d.jd.values+d.decimallongitude.values/360).astype(int) # changes at local noon
d['night']=night
nd=pd.to_datetime((night+0.0-2440587.5)*86400,unit='s'); d['doy']=nd.dayofyear; d['yr']=nd.year; d['mon']=nd.month
d['lun']=np.floor((d.jd-2451550.09766)/29.530588861).astype(int)
print('after dark sun<-6',len(d),'Cem',(d.genus=='Cemophora').sum(),' sun<-12:',(d.sun<-12).sum(),((d.genus=='Cemophora')&(d.sun<-12)).sum())
n0=len(d); d=d.sort_values('jd').drop_duplicates(['obs','night','species','genus']); print('after 1 per observer-night-species',len(d),'Cem',(d.genus=='Cemophora').sum())
d.drop(columns=['basisofrecord','eventdate']).to_pickle('dark.pkl')
print(d.genus.value_counts().head(30).to_dict())
