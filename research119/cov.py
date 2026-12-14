from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research118/cov.py').read_text().replace('.684','.630').replace('.587','.550').replace('.085','.065').replace('.093','.071').replace("('.8','.078','.083')","('.74','.077','.116')")
exec(s)
