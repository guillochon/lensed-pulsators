import json,sys
def rng(d,q,c=.75):
    k=min(range(len(d['q'])),key=lambda i:abs(d['q'][i]-q)); g=[s for s,r in zip(d['s'],d['f']) if r[k]>=c]
    if not g: return r'\ldots',None
    n=[s for s in d['s'] if g[0]<=s<=g[-1]]; return f'{g[0]:.1f}--{g[-1]:.1f}',len(n)==len(g)
for e,nm in(('14277','RRLYR-14277'),('29501','RRLYR-29501'),('15613','RRLYR-15613'),('23912','RRLYR-23912'),('04646','DSCT-04646')):
    a,b=[json.load(open(f'work/bin/sum_{m}_{e}.json')) for m in('src','lens')]; print(nm,'src',round(-a['best'][0],1),rng(a,.3),rng(a,1),'lens',round(-b['best'][0],1),rng(b,.1),rng(b,.01))
