from core import *
A,I,E=moongrid(); cls=classes(A,I)
print('fraction of evenings: below horizon %.3f bright-up %.3f between %.3f'%tuple((cls==k).mean() for k in(0,1,2)))
print('effort-day share (any herp) by class, state-days Mar-Oct:')
for nm,sp in G.items():
    for t in [sp]+[[q] for q in sp]:
        r=[]
        for kw in (dict(effort=True),dict(effort=False),dict(effort=True,resp='log')):
            x=ratio(t,cls,gm=sp,**kw); r.append(x)
        lab=nm.upper() if len(t)>1 else '  '+t[0]
        print(f"{lab:26s} n_up {r[0][3]:5.0f} n_dark {r[0][4]:5.0f} | effort: {r[0][0]:.2f} (x/{np.exp(r[0][1]):.2f}) z {r[0][2]:+.1f} | no effort: {r[1][0]:.2f} z {r[1][2]:+.1f} | log-count {r[2][0]:.2f} z {r[2][2]:+.1f}",flush=True)
