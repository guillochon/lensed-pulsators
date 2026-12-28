import re,glob,numpy as np,sys
D=sys.argv[1]
t=open(glob.glob(D+'/../papers/2006AcA*/fulltext.tex')[0]).read()
s=t[t.index('with periodic'):]
ev=[]
for m in re.finditer(r'OGLE(\d{6}\.\d\d)([+-]\d{6}\.\d) *& *([\d.]+)',t):
    r,d,p=m.groups(); ra=15*(int(r[:2])+int(r[2:4])/60+float(r[4:])/3600); de=-(int(d[1:3])+int(d[3:5])/60+float(d[5:])/3600); ev.append((m[0].split('&')[0],ra,de,float(p)))
V=[]
for f in glob.glob(D+'/cat/blg_*_ident.dat'):
    for l in open(f,errors='replace'):
        m=re.search(r'(\d\d):(\d\d):(\d\d\.\d+) +-(\d\d):(\d\d):(\d\d\.\d)',l)
        if m: g=[float(x) for x in m.groups()]; V.append((l.split()[0],l.split()[1],15*(g[0]+g[1]/60+g[2]/3600),-(g[3]+g[4]/60+g[5]/3600)))
a=np.array([v[2:] for v in V])
P={}
for f in glob.glob(D+'/cat/blg_*.dat'):
    if 'ident' in f: continue
    for l in open(f): 
        q=l.split(); P[q[0]]=q[1:4]
for e in ev:
    d=np.hypot((a[:,0]-e[1])*np.cos(np.radians(e[2])),a[:,1]-e[2])*3600; i=d.argmin(); print(e[0],e[3],'nearest',V[i][:2],round(d[i],2),P.get(V[i][0]))
