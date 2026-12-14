from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research159/cert.py').read_text().split("for j in [420")[0].replace("R('.5')+R(p-2)/8","R(p)/8"))
V4=hp(4,451,ev)
V6=hp(6,492,V4)
print(V4,V6)
from control import run
print(run(R('.006'),R('.15'),R('.95'),iv.sqrt,iv.exp,R))
assert V4<7101 and V6<84678500
assert run(R('.008'),R(0),R('.85'),iv.sqrt,iv.exp,R)<R('.023089')
