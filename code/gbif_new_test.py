"""Evening-Moon museum test for the three new night snake groups (rule in RULES.md, written before the fetch)."""
import gbif_test as gt, gbif_eve as ge, numpy as np
C=dict(ge.C); C.update({'California':(35,-117.5),'Nevada':(38,-116.5)}); SS=list(C)
FAM=['Colubridae','Viperidae','Elapidae','Leptotyphlopidae']; D0=gt.days
def merge(L,s):
    o={}
    for t in L: o.update(D0(t,s))
    return o
sn={s:merge(FAM,s) for s in SS}; ge.A=sn; ge.ST=SS; ge.C=C
SH=['Chionactis','Sonora occipitalis','Sonora annulata']; ge.days=lambda t,s: merge(SH,s) if t=='SHOVEL' else D0(t,s)
def line(nm,g,n=2000):
    try: q=ge.test(np.concatenate([ge.rows(t) for t in g]),n)
    except Exception as e: print(nm,'too few',repr(e)[:60]); return
    print('%-26s z %.2f (scaled %.2f) p %.4f | moonlit %.2f (%d), dark %.2f (%d), after midnight only %.2f, none %.2f | ratio %.2f'%(nm,q[0],q[1],q[2],q[4],q[8],q[5],q[9],q[6],q[7],q[4]/q[5]),flush=True)
line('THREE NEW GROUPS',['Phyllorhynchus','SHOVEL','Trimorphodon'])
for nm,t in (('leaf-nosed','Phyllorhynchus'),('shovel-nosed','SHOVEL'),('lyre','Trimorphodon'),('threadsnakes','Leptotyphlopidae')): line(nm,[t])
