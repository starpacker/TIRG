from opt import *
g,l,c,d,y=.678,2.521,.322,1.43,.054
print(obj([g,l,c,d,y]))
z=np.maximum(0,t-g)
q=(f+c*w+d*64*1.061*((2.08*.000466+26*.00115**2)*z*z+2.08*y*z**4))/x**4
print(x[q.argmax()],q.max())
for v in [.2,.4,.6,.8,1,1.2,1.5,2,3,4]:print(v,q[round(v/.005)-1])
