"""Reproduce the stationary finite-spacing residual price. No trajectory input."""
from pathlib import Path
import sys,hashlib,subprocess,os
home=Path(__file__).resolve().parent
def run(f,*args):
    subprocess.run([sys.executable,'-X','utf8','-B',str(home/f),*args],check=True)
def main():
    import cert
    sys.path.append(str(home.parent/'goal03r21'))
    import numpy as np
    for row in (home/'freeze.sha256').read_text().splitlines():
        sha,f=row.split()
        assert hashlib.sha256((home/f).read_bytes()).hexdigest()==sha
    if '--full' in sys.argv:
        run('nodes.py','7')
        run('sharp.py')
        run('high.py')
        run('calc.py','1','5','1500','9')
    if '--full' in sys.argv or '--audit' in sys.argv:run('audit.py')
    else:
        # Isolate the path used by the edge routines from the cert module.
        import audit
        audit.constants()
        audit.chain()
    for name in ['static.npy','sharp.npy','high.npy','main.npz','partial.npz','strong.npz']:
        path=home/name
        if name=='partial.npz' and not path.exists():continue
        print(name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
        if name.endswith('npz'):
            a=cert.read(name)
            if a>0:
                h=cert.R('.004' if name!='partial.npz' else '.001')
                w=sum(h*cert.R(x)*(81-2*u)/(cert.iv.exp(-u*h)-cert.iv.exp(-(81-u)*h)) for u,x in zip([12,21,48],['.115','.195','.92']))
                var=4*w*w*32*(3370+cert.R('6e-9'))
                import edge
                x=list(map(cert.R,['.010521','.079245','.155744']))
                c=2*cert.iv.sqrt(cert.R('1.631')*sum(cert.R(y)**2/m/(x[i-1]*x[i-2])**cert.R('.25') for i,(m,y) in enumerate(zip([6,12,24],['.115','.195','.92']))))
                L=(c*cert.R('.004')/h)**(cert.R(4)/3)
                B=[(L/u)**cert.R('.125') for u in x]
                w,var=edge.observable(B,h)
                print('flow price and second moment',float(c.b),float(L.b),float(var.b))
                print('normalized, mean, second moment, KL floor',float(a.a),float((a*h).a),float(var.b),float((2*(a*h)**2/var).a))
            if name=='strong.npz':
                assert a>cert.R('.00033737') and var<cert.R('.94223') and 2*(a*h)**2/var>cert.R('3.865e-12')
    print('Original discrete MH film unchanged. INCONCLUSIVE.')
if __name__=='__main__':main()
