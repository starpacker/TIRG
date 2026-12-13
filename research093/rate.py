from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research092/cert.py').read_text()
s=s.replace('6195','1948').replace('.243','.0764').replace('1215','382').replace('F(7);q=F(7,6);d=F(1,10)','F(3);q=F(3,2);d=F(9,20)').replace('2013','4000')
exec(s)
