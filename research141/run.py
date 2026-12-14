from pathlib import Path
here=Path(__file__).resolve().parent
raw=(here.parent/'research139/run.py').read_text().split('if __name__')[0]
raw=raw.replace("exec(code111.split('out=[]')[0])","exec(modify(code111.split('out=[]')[0]))")
records=[]
def modify(s):
 line='log+=np.minimum(0,H-J+(dot(u,u)-dot(back,back))/(4*d))-dot(mask*(ys-mu),ys-mu)/(4*d)'
 return s.replace(line,'''Astep=H-J+(dot(u,u)-dot(back,back))/(4*d)
   if score:
    m=(Astep[1]+Astep[2])/2
    kink=min(0,m)-np.minimum(0,Astep[1:]).mean()
    records.append([idx,len(records),j,*Astep,kink])
   '''+line)
exec(raw)
src141=code111[code111.index('out=[]'):]
src141=src141.replace('  loga,b,back','  records.clear()\n  loga,b,back').replace('  z=(1-2',"""  np.savetxt(here/f'edges{idx}.txt',records)
  z=(1-2""")
exec(src141)
