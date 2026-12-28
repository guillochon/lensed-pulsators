# ATLAS forced photometry (official server) for the known events. The token is read from .env and never printed.
import json,time,sys,urllib.request,urllib.parse,urllib.error,re
tok=[l.split('=',1)[1].strip().strip('"\'') for l in open('.env',encoding='utf8') if l.startswith('ATLAS_TOKEN=')][0]
B='https://fallingstar-data.com/forcedphot/'
def req(u,data=None):
    if not u.startswith(B): raise SystemExit('unexpected host')
    r=urllib.request.Request(u,data=urllib.parse.urlencode(data).encode() if data else None,headers={'Authorization':'Token '+tok,'Accept':'application/json','User-Agent':'python-client'})
    try:
        with urllib.request.urlopen(r,timeout=60) as h: return h.status,h.read()
    except urllib.error.HTTPError as e: return e.code,e.read()[:300]
def get(u):  # result files need no token
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=90) as h: return h.read()
C=json.load(open('work/ext/known.json')); Q='work/ext/atlas_tasks.json'
try: T=json.load(open(Q))
except OSError: T={}
if sys.argv[1]=='submit':
    for n in sys.argv[2:]:
        if n in T: continue
        ra,de=C[n]; s,b=req(B+'queue/',dict(ra=ra,dec=de,mjd_min=57200,mjd_max=61400,send_email=False,use_reduced=False)); print(n,s,b[:120] if s!=201 else '')
        if s==201: T[n]=json.loads(b)['url']; json.dump(T,open(Q,'w'))
        else: break
        time.sleep(2)
else:
    for n,u in T.items():
        f=f'dl/ext/known/atlas_{n}.txt'
        try: open(f); continue
        except OSError: pass
        s,b=req(u)
        if s!=200: print(n,s); continue
        j=json.loads(b)
        if j.get('finishtimestamp') and j.get('result_url'): d=get(j['result_url']); open(f,'wb').write(d); print(n,'done',len(d))
        else: print(n,'queued',j.get('queuepos'),j.get('starttimestamp'),j.get('error_msg'))
