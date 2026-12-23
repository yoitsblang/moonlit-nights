from new3 import *
q=['Shovel-nosed','Trimorphodon']
print('\n@@ shovel+lyre without Phyllorhynchus',f(rr(q)),'no effort',f(rr(q,effort=False)),same(q),'single',f(rr(q,mask=~(sum(core.C[t] for t in q)>1))))
for nm,sp in sets:
    v={ST[i]:rr(sp,states=[j for j in range(len(ST)) if j!=i]) for i in range(len(ST))}; k=max(v,key=lambda a:v[a][0]); w={y*10:rr(sp,mask=m(dec!=y)) for y in range(190,203)}; h=max(w,key=lambda a:w[a][0])
    print('@@',nm,'worst state out',k,f(v[k]),'worst decade out',h,f(w[h]))
