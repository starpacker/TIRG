from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research159/cert.py').read_text().split("for j in [420")[0].replace("R('.5')+R(p-2)/8","R(p)/8"))
src=(root/'research160/control.py').read_text().split(' # upper Riemann')[0].replace('5700','5400').replace('410','375').replace('7101','v4').replace('R(84678500)','v6').replace('s(84678500)','s(v6)').replace('s(6)',"s(R('4.694'))")
exec(src+' return B,E,F,J,d')
for v in (R('.4355'),ev):
 v4=hp(4,451,v)
 v6=hp(6,492,v4)
 T=R('.0096')
 s=iv.sqrt
 B,E,F,J,d=run(T,0,1,s,iv.exp,R)
 total=0
 n=1024
 for i in range(n):
  x=R(i+1)/n
  h=T*d*(R('.35')*x**2+R('.075')*x**4)
  x=R(i)/n
  y=R('.7')*x+R('.3')*x**3
  # upper right h; derivative wrt delta of f = 1-(1-y)^2+Bh*(1-2delta)/sqrt(delta*(1-delta))-(Bh)^2
  assert B*h<R('.7')
  e=E*h+2*F*h**2+4*J*h**3
  c=v*(R('.289')+R('.711')*(1-y)**2+2*s(R('.289')*R('.711'))*B*h+R('.711')*(B*h)**2)
  total+=(s(c)+e)**2
 ans=(R('.016')-T)*v+T*total/n
 print(v,ans,ans/(R('.016')*v))
 if v<R(1):assert ans/(R('.016')*v)<R('.84709')
 else:assert ans<R('.022052')
