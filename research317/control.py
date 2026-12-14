from pathlib import Path
root=Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0,str(root/'research289'))
ns={'__file__':str(root/'research289/source.py')}
exec((root/'research289/source.py').read_text().split('Y=np.vstack')[0].replace('here=root/"research274"\'))','here=root/"research274"\').replace("N=13\x27+src","N=14\x27+src"))'),ns)
source=ns['source']
src=(root/'research316/prefix.py').read_text()
src=src.replace('  out=[]','''  out=[]
  center=source(z)[:,:3].sum(1)[:,None]*1e-5
  F=mix_front(z)[1]
  slope=trial*.02*115*(1-np.exp(-2.6*i*d))
  # E[e0 (-.01<e,F>)]
  drift=-.01*2*d*F[:,0,0,0].real[:,None]*slope''')
src=src.replace('   A,w,v,_=edge(z,y,innov)','''   A,w,v,r=edge(z,y,innov)
   a=.01*dot(innov,F)[:,None]
   b=.01*dot(r,mix_front(y)[1])[:,None]
   C=sign*(b-a-center)*rho(i,z)-a*innov[:,0,0,0].real[:,None]*slope-drift''')
src=src.replace('w*rho(i,z)))','w*rho(i,z))-.95*C)').replace("with_name('weights.npy')","with_name('scores.npy')")
exec(src)
