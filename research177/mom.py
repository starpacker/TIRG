from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research167/joint.py').read_text()
s=s.replace('for j in range(64):','sd2=F(0)\nfor j in range(64):').replace(' Y=up(Y',' sd2+=sd**2\n Y=up(Y')
exec(s)
print(float(sd2/64))
assert sd2/64<F("2.995e-8")
