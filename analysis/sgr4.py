import urllib.request,urllib.parse,numpy as np,pickle,csv,io,time,os
s=open('py/spec1.py').read(); exec(s[:s.index('J=[]')])
V='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
P={'15613':(273.227792,-27.019250),'23912':(264.613042,-24.506306)}
def pr(k):
    n,(a,d)=k; b=urllib.request.urlopen(V+'?'+urllib.parse.urlencode([('-source','J/A+A/695/A211/tablec1'),('-c',f'{a} {d:+}'),('-c.rd','2'),('-out.max','99999')]+[('-out',x) for x in('OGLEIV','GaiaDR3','RAJ2000','DEJ2000','[Fe/H]','Dist')]),timeout=60).read().decode()
    return n,[r for r in (l.split('\t') for l in b.splitlines() if l and l[0]!='#') if r[0].startswith('OGLE-') and r[5].strip() and r[1].strip()]
with ThreadPoolExecutor(2) as p: T=dict(p.map(pr,P.items()))
rng=np.random.default_rng(0); L=[]
for n,R in T.items():
    f=[r for r in R if 21<float(r[5])<34]; m=[r for r in R if 6<float(r[5])<11]; m=[m[i] for i in rng.permutation(len(m))[:250]]; L+=[(n,'far',r) for r in f]+[(n,'near',r) for r in m]; print(n,len(R),len(f),flush=True)
ids=[t[2][1].strip() for t in L]; D={}
for i in range(0,len(ids),180):
    for _ in range(6):
        r=tap('https://gea.esac.esa.int/tap-server/tap/sync',"SELECT source_id,pmra,pmra_error,pmdec,pmdec_error,pmra_pmdec_corr,parallax,parallax_error,phot_g_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE source_id IN ("+','.join(ids[i:i+180])+")",40)
        if r.startswith('source_id'): break
        time.sleep(3)
    else: print('fail',i,r[:60]); continue
    for x in csv.DictReader(io.StringIO(r)): D[x['source_id']]=[float(v) if v else np.nan for k,v in x.items() if k!='source_id']
print('matched',len(D),'of',len(ids)); pickle.dump((L,D),open('work/spec/sgr4.pkl','wb'))
