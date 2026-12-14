from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research139/run.py').read_text().split("if __name__")[0])
p112=(here.parent/'research112/run.py').read_text()
exec(p112[p112.index('def passive'):p112.index('k1,k2')])
p137=(here.parent/'research137/run.py').read_text()
exec(p137[p137.index('ticks='):p137.index('source111=')].replace('research111','research139').replace('rows.clear()',"""np.savetxt(here/f'gauss{idx}.txt',rows)
 rows.clear()"""))
exec(p137[p137.index('source111='):])
