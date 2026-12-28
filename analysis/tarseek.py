import sys,subprocess,re
B='https://exoplanetarchive.ipac.caltech.edu/data/Contributed/MOA/bulk/'
def rng(f,a,n): 
    r=subprocess.run(['curl','-s','-m','60','-D','-','-r',f'{a}-{a+n-1}',B+f],capture_output=True).stdout; h,_,b=r.partition(b'\r\n\r\n')
    if b' 206' not in h.split(b'\r\n')[0]: raise SystemExit('no range: '+h[:300].decode('latin1'))
    return h,b
def head(f,a,n=400000):
    h,b=rng(f,a,n); i=0
    while True:
        i=b.find(b'ustar',i)
        if i<0: return None
        if i>=257:
            o=i-257; nm=b[o:o+100].split(b'\0')[0].decode('latin1'); sz=b[o+124:o+136].strip(b'\0 ')
            if re.fullmatch(rb'[0-7]+',sz) and (a+o)%512==0: return a+o,nm,int(sz,8),b[o+512:]
        i+=5
if __name__=='__main__':
    f=sys.argv[1]; h,b=rng(f,0,2048); tot=int(re.search(rb"(?i)content-range:[^/]*/(\d+)",h)[1]); print('size',tot)
    for q in (0,.1,.3,.5,.7,.9):
        r=head(f,int(tot*q)//512*512); print(q,r and r[:3], r and r[3][:0])
    r=head(f,0); print(r[3][:200])
