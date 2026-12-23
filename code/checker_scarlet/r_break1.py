from r_core import *
import time; t0=time.time()
e=classify(d); C=cem&dk; O=oth&dk; S=snk&dk
la=d.decimallatitude.values; lo=d.decimallongitude.values
print('--- same phase, Moon up vs down');
bp=d.ill.values>=0.5
e2=np.zeros(len(d),int); e2[bp&(d.moon.values>=10)]=1; e2[bp&(d.moon.values<0)]=-1
run('bright phase (ill>=.5): Moon up vs down',C,O,e2); run('  same, snakes',C,S,e2)
e3=np.zeros(len(d),int); e3[bp&(d.moon.values<0)]=1; e3[~bp&(d.moon.values<0)]=-1
run('Moon DOWN: bright phase vs dark phase',C,O,e3)
e4=np.zeros(len(d),int); e4[~bp&(d.moon.values>=10)]=1; e4[~bp&(d.moon.values<0)]=-1
run('dim phase (ill<.5): Moon up vs down',C,O,e4)
print('--- whole evening')
e5=np.where(bp,1,-1); run('phase only: ill>=.5 vs <.5',C,O,e5)
# evening mean moonlight 21:00-24:00 local mean time that night
nd=d.night.values
print('t',time.time()-t0)
print('--- hour of night (hours local mean time)')
for a,b in((17,20.5),(20.5,21.5),(21.5,22.5),(22.5,24),(0,6)):
    m=(d.lmt.values>=a)&(d.lmt.values<b); run(f'hour {a}-{b}',C&m,O,e,hh=0.75,nb=400)
print('--- season')
for a,b in((1,4),(5,5),(6,6),(7,7),(8,8),(9,12)):
    m=(d.mon.values>=a)&(d.mon.values<=b); run(f'month {a}-{b}',C&m,O,e,nb=400)
print('--- years')
for a,b in((2008,2019),(2020,2021),(2022,2022),(2023,2023),(2024,2024),(2025,2025),(2026,2026)):
    m=(d.yr.values>=a)&(d.yr.values<=b); run(f'years {a}-{b}',C&m,O,e,nb=400,yy=2)
print('--- place')
fl=(la<31)&(lo>-87.6)&~((lo>-82.0)&(la>30.75))
for n,m in(('Florida S of 27.5',fl&(la<27.5)),('Florida 27.5-31',fl&(la>=27.5)),('outside Florida',~fl),('  Carolinas/VA/GA etc (lon>-85)',~fl&(lo>-85)),('  west of 85W',~fl&(lo<=-85))):
    run(n,C&m,O,e,nb=400)
cell=(la//1).astype(int)*1000+(lo//1).astype(int)
vc=pd.Series(cell[C]).value_counts(); print('Cem per 1-deg cell top',vc.head(6).tolist())
run('drop top 3 1-deg cells',C&~np.isin(cell,vc.index[:3]),O,e,nb=400)
print('t',time.time()-t0)
