from pathlib import Path
exec((Path(__file__).resolve().parents[1]/'research124/check.py').read_text())
z=A.inv()*p
assert z==s.Matrix([-36,72])
print('limit components at .02',z/50,'area coefficient',response*curl/2500)
