from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research177/refine.py').read_text().replace('.000120','.000083').replace(' l=2.521',' l=3.34').replace('if g<.678','if g<.72').replace('(.678,.8)','(.72,.745)').replace('g*.000040614+88e-9','g*.000034275+211e-9').replace('for u in [0,.1]','for u in [.1]')
s=s.replace('print(a.x,a.fun)','print(a.x,a.fun);g,c,d,y,r,b=a.x;z=np.maximum(0,t-g+r);print(max((f+c*((1-r)*x-t)**2+d*64*1.061*((0.0552/64+.00115**2)*z*z+2*y*z**4)-c*r*r*x*x)/x**4))')
exec(s)
