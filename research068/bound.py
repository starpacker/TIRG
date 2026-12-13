from rows import *
from shell import dev
for i in range(8):
 z=load(i)
 assert min(z['H'][:,2])>F('.5')
assert F(4)*F('.045')*F('.8')<F('.15')
assert F(250)*F('1.76')**2-4*F('1.76')-1>750
assert 9+110+112*F('.59004')+64*(F('1.2')+4*dev+F('.18'))+6<400
print('tail outside 10,12 < exp(-36)')
