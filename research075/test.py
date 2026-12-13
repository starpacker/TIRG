from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research055/detect.py').read_text().replace('.001843','.001693').replace('.04435','.03896').replace('.00818','.007895').replace('[42,44]','[42,44,46]')
exec(s)

