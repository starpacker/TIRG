from pathlib import Path
src=Path(__file__).with_name('run.py').read_text()
code="""
 Y=y.max()
 Q=q.max()
 R=r.max()
 J=11.1*H
 # lower and upper bound on second coefficient
 rem=.002*(d/4*(Q*Y+12.99+82*(Y*Y+h))+d/24*J*Y+(R*Y+h)/4)
 c2=-rem if t>=0 else rem+.002*d/4*82**2
 c3=.002*.497*(d/12*(Q+3*82*Y)+d/72*J+(x.max()+Y+3*R)/24)
 c4=.002*.497**2*(d/12*82+1/24)
 P=max(P,m*p+phi*(l+t*c2-abs(t*t-1)*c3-abs(t*(t*t-3))*c4),m/2+(l-c3)/np.sqrt(2*np.pi))
"""
exec(src.replace(' B=sd*sd',code+' B=sd*sd').replace('mass.csv','direct.csv'))
