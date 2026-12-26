"""Exact coefficient reconstruction and directed (not shell-averaged) block checks."""
from pathlib import Path
import sys,json,re
from fractions import Fraction as F
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_replica_check'))
from tables import idx,K,q,L,R,opp,m,b,audit,home
def parse(name):
    s=(root/'logpoly.h').read_text().split(name+'[',1)[1].split('=',1)[1].split(';',1)[0]
    return list(map(F,re.findall(r'[\d.]+',s)))
def run():
    # M_k controls the mixed quartic via completion of a square.
    M=[F(j,1000) for j in [0,16,65,94,126,142,149,0,167,170]]
    shell=parse('lp_shell')
    cube=parse('lp_cube')
    assert len(shell)==60 and len(cube)==6
    A=F('.08151'),F('.04712')
    J=F('.000410'),F('.000713')
    c=[[F()]*6 for k in range(123)]
    d=[[F()]*2 for i in range(2)]
    for i in range(1,123):
        y=K[i]
        j0=L[i]//9
        j1=int(j0>1)
        v=m*L[i]/(50*(2*L[i]+3*m))+3*R(0,i,opp[i])
        w=F('.987')+R(i,opp[i])-b*v
        assert abs(v)<F('.033')
        d[j1][0]=max(d[j1][0],(w+4*M[j0]**2)/q[i])
        d[j1][1]=max(d[j1][1],abs(v)/q[i])
        for j in range(1,123):
            v=K[j]
            k=idx.get(tuple(-x-y for x,y in zip(y,v)))
            if not k or (j1 and L[j]==9):continue
            l=j1+int(L[j]>9)
            w=324*sum((y[a-1]*v[a-2]-y[a-2]*v[a-1])**2 for a in range(3))
            g=(m*(L[i]+L[j]+L[k])+w)/(100*(q[i]+q[j]+q[k]))+3*R(i,j,k)
            c[k][l]+=(g-M[j0]-M[L[j]//9])**2/(q[i]*q[j])
            c[k][l+3]+=1/(4*q[i]*q[j])
    for j in (0,1):
        assert d[j][0]<A[j] and d[j][1]<J[j]
    def upper(x):
        t=-((-x*10**13)//1)
        return '%d.%013d'%(t//10**13,t%10**13)
    for i in range(1,123):
        for j,x in enumerate(c[i]):
            v=shell[6*(L[i]//9)+j]
            assert (x==0 and v==0) or x<(v-F('1e-16'))**2,(i,j,float(x**.5),float(v))
            assert v*v<9*(cube[j]-F('1e-16'))**2*q[i]
    assert F(float('-.04166666666666666'))>-F(1,24)
    return {'diag':[[upper(x)for x in row]for row in d],
            'cube2':[upper(max(c[i][j]/(9*q[i])for i in range(1,123)))for j in range(6)],
            'modes':122,'zero_poly':str(R(0,0,0))}
if __name__=='__main__':
    res=run()
    print(res)
    f=root/'terms.json'
    if '--write'in sys.argv:
        with f.open('x')as ff:json.dump(res,ff,indent=1);ff.write('\n')
    else:assert res==json.loads(f.read_bytes())
