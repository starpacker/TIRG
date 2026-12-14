from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research270/check.py').read_text()
s=s.replace("Path(__file__).with_name('trial.npz')","Path(__file__).resolve().parents[1]/'research270/trial.npz'")
s=s.replace("  total+=iv.sqrt(H*(iv.exp(b)-iv.exp(-b))/2)+iv.sqrt(L*((iv.exp(b)+iv.exp(-b))/2-1))", """  sh=(iv.exp(b)-iv.exp(-b))/2
  ch=(iv.exp(b)+iv.exp(-b))/2
  o=sh-R('.525')*(sh+b*iv.exp(-b))/2
  e=ch-1-R('.525')*(sh-b*iv.exp(-b))/2
  total+=iv.sqrt(H*o)+iv.sqrt(L*e)""")
exec(s.split('assert total<')[0])
v=R('.000224')
u=(2+R('.471')*iv.sqrt(24))/46**2
den=u+4*v*iv.sqrt(u)+2*v*v
gap=R('1.46649e-6')-total-R('7.1e-9')
print(den,gap**2/den)
assert gap>R('4.15e-7')
assert gap**2/den>R('8.3e-11')
