"""Why does the brightest step show no drop? by month and by Moon age, all six night snakes"""
src=open('dose2.py',encoding='utf8').read(); src=src[:src.index('B=[-1')]; exec(src)
L,A=G['all six night snakes']; ge.A=A; ge.ST=list(A); ge.C=C; P=[]; 
for i,t in enumerate(L):
    r=ge.rows(t); P.append(np.column_stack([r,np.full(len(r),i)]))
R=np.concatenate(P); o,x,p,e,m,lit,sp=R.T; light=np.where(e>0,lit*np.sin(np.radians(np.clip(e,0,90))),-.5); mo=np.array([dt.date.fromordinal(int(q)).month for q in o]); ph=((o+1/6+7/24-gt.EPO)/gt.LM)%1
def s(k): return '%.2f (%d found, %.0f expected)'%(x[k].sum()/max(p[k].sum(),1e-9),x[k].sum(),p[k].sum())
top=light>=.7; print('top step',s(top)); 
for a in range(1,13):
    k=mo==a
    if (k&top).sum()>10: print('month',a,'top',s(k&top),'| 0.3-0.7',s(k&(light>=.3)&(light<.7)),'| down',s(k&(e<0)))
for a,b in ((0,.25),(.25,.4),(.4,.5),(.5,.6)): k=(ph>=a)&(ph<b); print('moon age',a,b,'top',s(k&top),'mid',s(k&(light>=.3)&(light<.7)))
z=np.bincount(sp[top].astype(int),x[top],len(L)); q=np.bincount(sp[top].astype(int),p[top],len(L)); print({t:'%d/%.0f'%(u,v) for t,u,v in zip(L,z,q)})
su=(mo>=5)&(mo<=8); print('May-Aug: top',s(su&top),'mid',s(su&(light>=.3)&(light<.7)),'down',s(su&(e<0))); print('Apr-May top',s((mo>=4)&(mo<=5)&top))
# finer height split of nearly full evenings
for lo,hi in ((10,20),(20,30),(30,45),(45,60),(60,91)): k=(lit>.75)&(e>=lo)&(e<hi); print('lit>75%, height',lo,hi,s(k))
