from pathlib import Path
here=Path(__file__).resolve().parent
s=(here.parent/'research099/check.py').read_text()
exec(s.split("l=R('7.6')")[0])
end=delta*128*R('1e-7')*287**2*840**4+exp(-100)
for i in range(575,9,-1):
 t=R(i)/10
 y=dev(t)-R('.25')
 while not lower(y)>prob(t):y-=R('.02')
 b=upper(y-sqrt(2*t))
 end+=b/10
 if i in [76,62,50,40,30,25,20,15,10]:
  z={76:45,62:40,50:33,40:28,30:23,25:20,20:17,15:14,10:10}[i]
  v=(z-2*t)/sqrt(2*t)
  out=2*end+sqrt(2*b*end)+2*sqrt(2*t)*phi(v)/(1+v*v)
  print(i,z,out)
