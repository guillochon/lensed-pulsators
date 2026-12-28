import urllib.request,urllib.parse,zipfile,io,os,time
from concurrent.futures import ThreadPoolExecutor
I={'14277':'4063090743461747328','29501':'4068539029692086912','15613':'4052499384268721152','04308':'4041682835534182272','04646':'4062657604783899392','23912a':'4068259272807703040','23912b':'4068259272833830528'}
def g(k):
    n,t=k
    for i in range(2):
        try:
            u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode(dict(RETRIEVAL_TYPE=t,ID=I[n],RELEASE='Gaia DR4',FORMAT='votable_plain',DATA_STRUCTURE='DATAMODEL_STANDARD'))
            b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=45).read()
            if b[:2]==b'PK':
                z=zipfile.ZipFile(io.BytesIO(b)); o=[]
                for f in z.namelist():
                    p=f'work/spec/dl/{n}__{t}__{os.path.basename(f)}'; open(p,'wb').write(z.read(f)); o.append((os.path.basename(f),len(z.read(f))))
                return n,t,o
            open(f'work/spec/dl/{n}__{t}.raw','wb').write(b); return n,t,len(b),b[:200]
        except urllib.error.HTTPError as e: r=('HTTP',e.code,e.read()[-350:]); 
        except Exception as e: r=repr(e)[:100]
        time.sleep(3)
    return n,t,r
J=[(n,t) for t in('EPOCH_PHOTOMETRY','MEAN_SPECTRUM_XP','EPOCH_SPECTRUM_XP') for n in I]
with ThreadPoolExecutor(4) as p:
    for r in p.map(g,J): print(r,flush=True)
