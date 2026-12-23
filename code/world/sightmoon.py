"""Forward test on photo sightings after dark. Rule: ../RULES.md. usage: sightmoon.py GENUS... (py -3.12; needs inat.npz from prep)"""
import sys,os,re,numpy as np,datetime as dt,csv; sys.path[:0]=['F:/MoonLife']
from zoneinfo import ZoneInfo
from moonup import alt,local
from third import sun,mh
from math import erf,sqrt
SYN=29.530588
def zones():
    import tzdata; Z=[]
    for l in open(os.path.dirname(tzdata.__file__)+'/zoneinfo/zone1970.tab',encoding='utf8'):
        if l[0]=='#': continue
        c=l.split('\t'); m=re.match(r'([+-]\d+)([+-]\d+)$',c[1]); v=[]
        for s,n in ((m[1],2),(m[2],3)): g=-1 if s[0]=='-' else 1; s=s[1:]; v.append(g*(int(s[:n])+int(s[n:n+2])/60))
        Z.append((v[0],v[1],c[2].strip()))
    return Z
def offsets(days,mins,la,lo):
    """hours from UTC of the local clock at each place, by the nearest reference city"""
    Z=zones(); zl=np.array([[a,b] for a,b,_ in Z]); near=np.empty(len(la),int); xyz=lambda a,b: np.stack([np.cos(np.radians(a))*np.cos(np.radians(b)),np.cos(np.radians(a))*np.sin(np.radians(b)),np.sin(np.radians(a))],-1); C=xyz(zl[:,0],zl[:,1])
    for i in range(0,len(la),200000): near[i:i+200000]=(xyz(la[i:i+200000],lo[i:i+200000])@C.T).argmax(1)
    o=np.zeros(len(la)); K=near.astype(np.int64)*4000000+days; u,iv=np.unique(K,return_inverse=True); r=np.empty(len(u))
    for i,k in enumerate(u): z=ZoneInfo(Z[k//4000000][2]); r[i]=dt.datetime.combine(dt.date.fromordinal(int(k%4000000)),dt.time(21),tzinfo=z).utcoffset().total_seconds()/3600
    return r[iv]
def build():
    import subprocess; code="import pyarrow.parquet as pq,pyarrow.compute as pc,numpy as np; T=pq.read_table('F:/MoonLife/world/inat_squamata.parquet',columns=['gbifid','genus','eventdate','decimallatitude','decimallongitude','coordinateuncertaintyinmeters']); T=T.filter(pc.and_(pc.and_(pc.is_valid(T['eventdate']),pc.is_valid(T['genus'])),pc.is_valid(T['decimallatitude']))); s=pc.cast(T['eventdate'],'int64').to_numpy()//1000; np.savez('F:/MoonLife/world/inat.npz',s=s,id=np.array(T['gbifid'].to_pylist(),dtype='U12'),g=np.array(T['genus'].to_pylist(),dtype='U30'),la=T['decimallatitude'].to_numpy(),lo=T['decimallongitude'].to_numpy(),u=pc.fill_null(T['coordinateuncertaintyinmeters'],0).to_numpy())"
    subprocess.run(['C:/AI/venvs/predict/Scripts/python.exe','-c',code],check=True); D=np.load('inat.npz'); s=D['s']; k=(s%86400!=0)&(s>0); s,la,lo,g,id_,u=[D[x][k] for x in ('s','la','lo','g','id','u')]; days=s//86400+719163; o=offsets(days,0,la,lo); jd=s/86400+2440587.5-o/24
    np.savez('inat2.npz',jd=jd,off=o,la=la,lo=lo,g=g,id=id_,u=u,day=days); print(len(jd),'sightings with a clock')
if __name__=='__main__':
    if not os.path.exists('inat2.npz'): build()
    D=np.load('inat2.npz'); d=dict(zip(D['id'],D['off'])); n=[]
    for f in ('Coleonyx variegatus','Hypsiglena','Trimorphodon','Crotalus cerastes'):
        for x in csv.DictReader(open(f'../times/{f}.csv',encoding='utf8')):
            m=re.match(r'\d\d:\d\d(?::\d\d)?.*?([+-]\d\d):?(\d\d)$',x['time'] or '')
            if m and x['key'] in d: n.append(d[x['key']]-int(m[1])-(-1 if m[1][0]=='-' else 1)*int(m[2])/60)
    n=np.array(n); print('zone check, hours off:',{float(v):int((n==v).sum()) for v in np.unique(n)})
