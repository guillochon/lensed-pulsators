import json,pandas as pd,numpy as np,urllib.request,urllib.parse; from concurrent.futures import ThreadPoolExecutor
z=pd.read_pickle('work/md/list.pkl').drop_duplicates('id').set_index('id'); q=sorted(json.load(open('work/md/flat_top.json')),key=lambda r:r['z90'])[:40]
def g(r):
    p=z.loc[r['id']]; o=[]
    for s,c in(('II/246/out',['Jmag','Hmag','Kmag']),('II/293/glimpse',['3.6mag','8.0mag'])):
        try:
            b=urllib.request.urlopen(urllib.request.Request('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode([('-source',s),('-c',f'{p.ra:.6f} {p.de:+.6f}'),('-c.rs','1.5'),('-out.max','5'),('-out.add','_r')]+[('-out',x) for x in c]),headers={'User-Agent':'python-client'}),timeout=40).read().decode(); o.append(' ; '.join(l.replace('\t',' ') for l in [l for l in b.splitlines() if l and l[0]!='#'][3:]))
        except Exception as e: o.append(repr(e)[:40])
    return r['id'],'I=%.1f P=%.0f'%(p.m1,p.per),'2MASS r,J,H,K:',o[0],'| GLIMPSE r,3.6,8:',o[1]
with ThreadPoolExecutor(3) as p:
    for r in p.map(g,q): print(*r)
