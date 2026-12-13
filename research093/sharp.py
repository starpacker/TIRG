from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research092/cert.py').read_text()
s=s.replace('6195','1652').replace('.243','.0648').replace('1215','324').replace('F(7);q=F(7,6);d=F(1,10)','F(3);q=F(3,2);d=F(1,2)').replace('2013','4000')
exec(s)

assert s+t+flow<3022
