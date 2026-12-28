import subprocess,sys
from concurrent.futures import ThreadPoolExecutor
J=[(m,e,j,4) for m in ('src','lens') for e in ('29501','23912','04646') for j in range(4)]
def r(a): 
    q=subprocess.run([sys.executable,'py/binf2.py',*map(str,a)],capture_output=True,text=True); print(a,q.stdout.strip().splitlines()[:1],q.stdout.strip().splitlines()[-1:],q.stderr.strip()[-300:],flush=True)
with ThreadPoolExecutor(4) as p: list(p.map(r,J))
print('ALLDONE',flush=True)
