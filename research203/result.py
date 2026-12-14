from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research198/disc.py').read_text().split('import sys')[1]
exec("import sys"+s.replace('.00301151','.00298871').replace('116,117,118','117,118,119'))
