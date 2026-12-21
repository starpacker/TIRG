"""The fixed Fourier ball, including the orbit split at 81."""
from flow import make,here,K,F,fmt,sys,json
from contextlib import redirect_stdout
from io import StringIO
sys.path.insert(0,str(here.parents[1]/'goal03r14'))
with redirect_stdout(StringIO()):
    from proof import certify,shell,size

def main():
    rows,w,d=make()
    # 03R14 requires a common weight for each squared frequency.
    a=[max(w[i] for i,k in enumerate(K) if k==j) for j in shell]
    with redirect_stdout(StringIO()):
        b=certify(a,F(1),F('1.6'))
    at=F('1.260486')
    assert F(json.loads((here/'flow.json').read_bytes())['mu_U_squared_upper'])<at
    D=[1+k+F('4.313')/2 for k in K]
    lo=sum(w[i]/D[i] for i in w)-at/4*max(w[i]/D[i]**2 for i in w)
    return dict(shells=list(map(int,shell)),c_majorizer=[fmt(x,-1) for x in a],
                c_lower=fmt(lo),c_upper=fmt(b,-1))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
