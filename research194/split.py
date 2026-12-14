from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research181/stein.py').read_text()
s=s.replace(' for p,u',' pure=0;visible=0\n for p,u').replace('  r+=h','  if p[0]%2 and u[0]%2 and v[0]%2:pure+=h*w*w\n  if all(abs(i[0])==1 and i[2]==0 and i[0]*i[1] in (0,1,2) for i in (p,u,v)):visible+=h*w*w\n  r+=h')
s=s.split(' c=F(')[0]+'''
 print(j,float(hi**2/q(a)),float(t/6),float(pure/6),float(visible/6))
'''
exec(s)
