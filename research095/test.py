from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research055/detect.py').read_text().replace('.001843','.001657').replace('.04435','.038603').replace('.00818','.00675').replace('[42,44]','[48,50,52,54,56]').replace('.358','.167').replace('F(4,3)','(F(4,3)/F(".684"))').replace('.000061049','.000061065')
exec(s)
assert loss<F('.006715')
assert risk(52)>F('.2')
exec((Path(__file__).resolve().parents[1]/'research076/kl.py').read_text().replace('.007810','.006715'))
