"""Reproduce cached estimates, optionally recomputing per-word costs from temporary tables."""
from pathlib import Path
import sys, argparse, tempfile, subprocess
import numpy as np

def mini_test():
    from cross_high import f, sym, lib, prices
    from audit_high import mini
    from test_gram import enumerate_direct
    with lib() as api:
        for s,i in zip('ad',(f.root[0], f.root[2])):
            group = sym[list(f.stab((i,)))]
            H,A = mini(i,6)
            T,B = mini(i,5)
            for j,X in enumerate((A,B)):
                X *= np.sin(1.3*np.arange(X.size).reshape(X.shape)+.6*j)
            gram = prices(api,s,H,A,T,B)
            for k in range(3):
                y = np.cos((np.arange(10)+.25)*(k+1.7))
                a = A[:,k*10:k*10+10]@y
                b = B[:,k*10:k*10+10]@y
                v = enumerate_direct(group,a,H,2)
                for word,c in enumerate_direct(group,b,T,3).items():
                    v[word] = v.get(word,0.)+c
                w = enumerate_direct(group,a,H,3)
                for j,field in enumerate((v,w)):
                    target = sum(c*c for c in field.values())
                    actual = y @ gram[j,k] @ y
                    print(s,k,j+7,actual,target,abs(actual/target-1),flush=True)
                    np.testing.assert_allclose(actual,target,rtol=2.e-10,atol=0.)

def run():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mini',action='store_true')
    parser.add_argument('--algebra',action='store_true')
    parser.add_argument('--work',type=Path,nargs=5,metavar=('one','five','ang','rh','bern'))
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    def call(name,*rest):
        subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).with_name(name+'.py')),*map(str,rest)],check=True)
    if args.algebra:
        call('contract')
        call('contract','--two')
    if args.mini:mini_test()
    if args.work:
        one,five,ang,rh,bern=(x.resolve()for x in args.work)
        if args.full:
            bern=Path(tempfile.mkdtemp(prefix='tirg-onebern-audit-'))
            print('new work directory',bern,flush=True)
            call('cross_low',one,five,bern)
            call('cross_high',one,five,bern)
        call('pricing',bern)
        call('bern',ang,rh,16)
        call('freq',ang,rh)
        call('contact',ang,rh)
    else:
        assert not args.full
        call('pricing')
        call('freq')
    call('finish')

if __name__=='__main__':run()
