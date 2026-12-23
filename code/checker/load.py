import json,glob,os,re,datetime as dt
D=r'F:\MoonLife\gbif'
def load():
    out={}
    for f in glob.glob(D+r'\*.json'):
        b=os.path.basename(f)[:-5]
        tax,st=b.rsplit('_',1)
        d=json.load(open(f,encoding='utf8'))
        r={}
        for k,v in d.items():
            if re.fullmatch(r'\d{4}-\d\d-\d\d',k):
                try: x=dt.date.fromisoformat(k)
                except ValueError: continue
                r[x]=v
        out[(tax,st)]=(r,sum(d.values()),len(d))
    return out
if __name__=='__main__':
    o=load()
    T=sorted({k[0] for k in o}); S=sorted({k[1] for k in o})
    print(S)
    for t in T:
        n=sum(sum(o[(t,s)][0].values()) for s in S if (t,s) in o)
        nd=sum(len(o[(t,s)][0]) for s in S if (t,s) in o)
        al=sum(o[(t,s)][1] for s in S if (t,s) in o)
        ys=sorted(d.year for s in S if (t,s) in o for d in o[(t,s)][0])
        mx=max((v,str(d),s) for s in S if (t,s) in o for d,v in o[(t,s)][0].items())
        d1=sum(1 for s in S if (t,s) in o for d in o[(t,s)][0] if d.day==1)
        print(f"{t:28s} files {sum((t,s) in o for s in S):3d} all {al:7d} exact {n:7d} statedays {nd:6d} yrs {ys[0]}-{ys[len(ys)//2]}-{ys[-1]} max {mx} day1 {d1/nd:.3f}")
