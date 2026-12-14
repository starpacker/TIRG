from fractions import Fraction as F
from math import pi,sqrt
c=F(3,16)
lin=2*F(45,2)**2*2/c
cub=-4*45**2
R=c/2
print('linear cubic total (units 1/sqrt(pi))',lin,cub,lin+cub)
assert lin+cub==2700
gap=(lin+cub)/R/16/2500
print('log coefficient',gap)
assert gap==F(18,25)
assert F(96,2*16**2)==F(3,16)
from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research216/check.py').read_text())
