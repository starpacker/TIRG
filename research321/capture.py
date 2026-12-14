from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research072/capture.py').read_text()
g=(root/'research320/orbit.py').read_text()
exec(src[:src.index('phase=')]+g[g.index('def orbit'):g.index('for j in range(3)')].replace('range(32)','range(16)').replace('def orbit','def rotate')+src[src.index('def collect'):])
