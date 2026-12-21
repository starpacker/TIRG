"""Uniform-mode obstruction to pointwise scalar gauge pricing."""
from fractions import Fraction as F
m,b,s=map(F,('2.974','.824','23'))
d=123
V=(m*((m-1)*s+b*b*m-s*s/2)-d*(m-1-s/2))/2
cost=(m*m*b*b+s*(m-F(d,s))**2)/4
assert V==F('263.052935365888')
assert F('33.902869856857')<cost<F('33.902869856858')
assert V>cost
print('Homogeneous Gaussian test lower bounds V and derivative fee:',V,cost)
