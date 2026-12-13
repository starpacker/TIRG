from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research023/independent.py').read_text()
exec(s.split('M=sum(ceil')[0])
scale={K[i]:d[i] for i in K}
s=(root/'research083/cert.py').read_text()
s=s[:s.index(' print(q')].replace('(10,6,1388),(19,12,1388)','(10,6,1500),(19,12,1500)').replace('W1+W2','W1').replace("+R('.0004')*246","")
s+="""
 v=R(scale[q])/grid/q
 a=1+offset-loss
 print(q,'a',a,'v',v)
 for j in [4,8,12,16]:
  t=j*h
  disc=v*(1-(1-h*a/v)**j)/t
  z=t*(q+R('1.685'))
  cont=(1-iv.exp(-z))/z
  print(j,disc,cont,cont-disc)
"""
exec(s)
# 082 signed test also holds for these smaller shells
for m in [6,12,24]:
 lb=(R('5276.86')+R('23.43')+R('120.15')-R('29.34')-(R(1)/3+R(2)/m)*iv.sqrt(iv.sqrt(34*45**3))-2*iv.sqrt(R('3.37')))/(2*iv.sqrt(iv.pi))
 print(m,lb)
 assert lb>1500
