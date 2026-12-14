from pathlib import Path
here=Path(__file__).resolve().parent
source=(here/'run.py').read_text()
source=source.replace("  vis=np.zeros(5)","  flags=np.zeros(5)\n  vis=np.zeros(5)").replace("   vis+=sign","   flags+=flag\n   vis+=sign").replace("[sign,R,L,M,vis]","[sign,R,L,M,vis,flags]")
exec(source.replace('exec(src)',"""exec(src.replace("f'film","f'split"))"""))
