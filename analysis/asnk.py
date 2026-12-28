# ASAS-SN Sky Patrol V3 (official API) near the known events; token read from .env, never printed
import json,urllib.request,urllib.parse,urllib.error,time
tok=[l.split('=',1)[1].strip().strip('"\'') for l in open('.env',encoding='utf8') if l.startswith('ASASSNV3_TOKEN=')][0]
def req(p):
    r=urllib.request.Request('https://asassn-v3.ifa.hawaii.edu/v3/'+p,headers={'Authorization':'Bearer '+tok,'User-Agent':'python-client'})
    try: return urllib.request.urlopen(r,timeout=60).read().decode()
    except urllib.error.HTTPError as e: return 'HTTP %d '%e.code+e.read().decode()[:150]
print('account',req('account')[:0] or 'ok')
for n,(ra,de) in json.load(open('work/ext/known.json')).items():
    b=req('stars/cone?'+urllib.parse.urlencode(dict(ra=ra,dec=de,r=16,limit=60,format='json')))
    if b[:4]=='HTTP': print(n,b); break
    j=json.loads(b); 
    if n=='DSCT-04646': print(str(j)[:700])
    R=j if isinstance(j,list) else j.get('rows') or j.get('data') or []
    json.dump(j,open(f'dl/ext/known/asn_{n}.json','w')); print(n,len(R)); time.sleep(1.5)
