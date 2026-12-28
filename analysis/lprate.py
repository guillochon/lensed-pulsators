import sys,json,re,numpy as np; sys.argv=['x','py','dl','work']; s=open('py/expect.py').read().split("from sel import ok")[0].replace("'/cat/[bg]*_ident.dat'","'/cat/o3lpv_ident.dat'"); exec(s)
S=[r for r in json.load(open('work/scan_o3lpv.json')) if 'd' in r]; cls={}
for cc in('OSARGs','SRVs','Miras'):
    for l in open(f'dl/cat/o3lpv_{cc}.dat'): cls[l.split()[0]]=cc
for cc in('OSARGs','SRVs','Miras'):
    q=[x for x in S if cls[x['id']]==cc and x['id'] in pos]; R=0
    for i in range(0,len(q),20000): z=q[i:i+20000]; r,*_=rate([x['id'] for x in z]); R+=(r*np.array([x['span'] for x in z])/365.25).sum()
    print(cc,len(q),'raw expected %.1f'%R)
