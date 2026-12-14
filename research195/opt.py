from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research177/refine.py').read_text()
s=s.replace('.000120','.000083').replace('g,c,d,y,r,b=v','g,c,d,y,r,b,l=v').replace('l=2.521','').replace('if g<.678:return 1','').replace('(.678,.8)','(.59,.745)').replace('(0,.005)]','(0,.005),(2.2,3.4)]').replace('g*.000040614+88e-9','g*.0000263+max(g,.6*l*(.976+(1-np.exp(-l))*.90/(2*l))*3/8)*.0000072+159e-9').replace('for u in [0,.1]','for u in [.1]')
exec(s)
