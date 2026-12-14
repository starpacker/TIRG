from pathlib import Path
here=Path(__file__).resolve().parent.parent
exec((here/'research159/cert.py').read_text().split("for j in [420")[0].replace("R('.5')+R(p-2)/8","R(p)/8"))
assert tail(2)<1
v=R('.4355')
v4=hp(4,451,v)
v6=hp(6,492,v4)
print(v4,v6)
src=(here/'research160/control.py').read_text().split('if __name__')[0]
exec(src.replace("R('.026087')/R('.016')","v").replace("7101","v4").replace("R(84678500)","v6").replace("s(84678500)","s(v6)"))
print(run(R('.008'),R(0),R('.85'),iv.sqrt,iv.exp,R)/(v*R('.016')))
assert run(R('.008'),R(0),R('.85'),iv.sqrt,iv.exp,R)<R('.886')*v*R('.016')
