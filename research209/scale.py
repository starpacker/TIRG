import numpy as np
for R in (480,500,520,540,560,580):
 z=np.arange(.25,.8,.001)
 # second radial cost improved for coord with U>=1.5 t^3 r +t2 w2/4
 # sqrt(U) term absorbed by relative eta=.01, price .00081^2*6/(.04 h) r
 # radius<=2t charge up to 6t. optimize (sqrt(1+w2)-1)<=w2/2
 cost=np.maximum(0,.00025*.99-(3+.099)/(z*R)**2)**2/.004
 y=(.954+z)/8-cost*z**6*R**2
 gain=.05675-523/R**2+.000078*R+.0624
 print(R,z[y.argmax()],y.max(),gain)
