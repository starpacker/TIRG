from fractions import Fraction as F
import json
a=F(1,16);eps=F(1,100)
assert -F(1,8)+3*eps+F(5,4)*a < 0
assert -F(3,8)+3*eps+F(9,4)*a < 0
assert -F(3,4)+eps+F(3,2)*a < 0
thresholds={.75:'.002895',.775:'.033003',.8:'.074776'}
for row in json.load(open('LINKED.json')):
    if row['beta'] in thresholds: assert F(row['exact']) > F(thresholds[row['beta']])
print('exact signs and mesoscopic exponent guards PASS')
