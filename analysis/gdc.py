import json,re,numpy as np,sys; sys.argv=['x']; exec(open('py/exprate.py').read().split("if __name__")[0].split("d=pd.read_csv")[0]); src=open('py/exprate.py').read(); exec("def rho"+src.split("def rho")[1].split("def tau")[0]); exec("def tau"+src.split("def tau")[2].split("print('checks")[0])
from astropy.coordinates import SkyCoord
P={}
for l in open('dl/cat/gd_cep_ident.dat'):
    m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d)',l)
    if m: P[l.split()[0]]=(m[1],m[2])
R=[r for r in json.load(open('work/ext/mc_gd_cep.json')) if r.get('d',0)>0 and r['id'] in P]; c=SkyCoord([P[r['id']][0] for r in R],[P[r['id']][1] for r in R],unit=('hourangle','deg')).galactic
for D in (4,8,12): T=tau(c.l.deg,c.b.deg,np.full(len(R),D)); print(D,'kpc: expected %.4f'%sum(2/np.pi*T/45*365.25*np.minimum([r['span'] for r in R],3000)/365.25))
