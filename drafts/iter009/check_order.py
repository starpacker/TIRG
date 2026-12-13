import gzip,numpy as np
from inputs import data
a,z,c=data()
y=z[:,:,:,0]
# only upper endpoints for slope stored. Use physical identity q[j,6] and w[j,6] instead
