from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research331/control.py').read_text()
base=(root/'research330/stein.py').read_text()
model2=base[base.index('def model'):base.index('def gate_deriv')]
model2=model2[:model2.index(' U=.01')]+"""
 U=.01*(F0+F1+F2)*hidden
 D=.02*BT(V+H/2,e*obs)*hidden
"""+model2[model2.index(' np.add.at'):]
exec(src.replace('def compute(data,rev):',model2+'\ndef compute(data,rev):').replace("research331/data.npy","research332/data.npy"))
