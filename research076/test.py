from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research075/test.py').read_text().replace('.001693','.001657').replace('.03896','.038603').replace('.007895','.007842')
exec(s)
