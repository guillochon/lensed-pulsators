s=open('py/spec1.py').read(); exec(s[:s.index('J=[]')]); from concurrent.futures import as_completed
def get(u,data=None,t=50):
    try: return urllib.request.urlopen(urllib.request.Request(u,data,{'User-Agent':'python-client'}),timeout=t).read().decode(errors='replace')
    except urllib.error.HTTPError as e: return 'HTTP %s %s'%(e.code,e.read()[:120])
    except Exception as e: return 'ERR '+repr(e)[:90]
def gem(n):
    r=get('https://archive.gemini.edu/jsonsummary/spectroscopy/science/ra=%f/dec=%f/sr=8'%S[n]) 
    try: return [(x.get('object'),x.get('instrument'),x.get('ut_datetime')) for x in json.loads(r)][:8]
    except Exception: return r[:120]
def mast(n):
    q={'service':'Mast.Caom.Filtered.Position','format':'json','params':{'columns':'obs_collection,instrument_name,dataproduct_type,target_name,t_min','filters':[{'paramName':'obs_collection','values':['HST','JWST','HLA','GALEX']}],'position':'%f, %f, 0.0015'%S[n]}}
    r=get('https://mast.stsci.edu/api/v0/invoke',urllib.parse.urlencode({'request':json.dumps(q)}).encode())
    try: return sorted({(x['obs_collection'],x['instrument_name'],x['dataproduct_type'],x['target_name']) for x in json.loads(r)['data']})[:14]
    except Exception: return r[:200]
def koa(i):
    r=tap('https://koa.ipac.caltech.edu/TAP/sync',"SELECT targname,ra,dec,date_obs FROM %s WHERE "%i+' OR '.join(f"(ra BETWEEN {a-.004} AND {a+.004} AND dec BETWEEN {d-.003} AND {d+.003})" for a,d in S.values()),50); return r[:200].strip()
p=ThreadPoolExecutor(6); fs={}
for n in S: fs[p.submit(gem,n)]='Gemini '+n; fs[p.submit(mast,n)]='MAST '+n
for i in('koa_hires','koa_deimos','koa_lris','koa_esi','koa_nirspec','koa_mosfire','koa_nirc2','koa_kcwi','koa_osiris'): fs[p.submit(koa,i)]=i
for q in as_completed(fs): print(fs[q],q.result(),flush=True)
