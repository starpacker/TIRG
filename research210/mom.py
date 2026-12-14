from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research198/mom.py').read_text().replace("s=s.replace('for j",'''s=s.replace("F('2.698e-8')","F('2.078e-8')").replace("F('1.891e-8')","F('1.443e-8')").replace("3.078e-9","1.669e-9")
s=s.replace('for j''')
exec(s)
assert X<F('.052368') and Y<F('.014557') and sd2/64<F('2.292e-8')
