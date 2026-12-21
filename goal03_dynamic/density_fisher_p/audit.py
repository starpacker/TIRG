"""No project imports. Independent 72-digit audit of all prices from displayed inputs."""
from decimal import Decimal as D,getcontext,ROUND_CEILING
from fractions import Fraction as F
from pathlib import Path
import json,sys
getcontext().prec=72
here=Path(__file__).resolve().parent
def read(x):return json.loads((here.parent/('density_'+x+'.json')).read_bytes())
def dec(x):
    y=F(x)
    return D(y.numerator)/int(y.denominator)
def close(v,q):
    assert -D('1e-62')<=dec(q)-v<D('2e-22'),(v,q)
def history(cam,w,M,N,n):
    a=read('static_lift/checked')[cam]
    S,J,C,G=(D(a[k])for k in ('nonJ_rms','Jv','J2_lower','gradient_charge'))
    Z,L,V,p=(D(n[k])for k in ('Z','Q2','Q4','P4'))
    x=M.sqrt()*(N.sqrt()+2*p+w*V)*(D('.016')/2).sqrt()
    choices=[]
    for i in range(1024):
        z=Z*(D(i+1)/1024).sqrt()
        v=S+z/2
        instant=min(2*J-C+G+v*v,((v+(4*J+v*v).sqrt())/2)**2)
        d=Z*(D(1024-i)/1024).sqrt()+(1-w)*L
        # Integral by r=sqrt(t/T), average of 2r(xr+d)^2.
        h=2*sum(c/(j+2)for j,c in enumerate((d*d,2*x*d,x*x)))
        choices.append((instant+h,i,instant,h,x,d))
    return max(choices)
def main():
    x=read('fisher_cost/balanced')
    old=read('hist_scale/movie')
    m=x['movie'];norm=x['norm']
    assert old['candidates']['norm']==norm
    costs={}
    for cam in 'AB':
        base=read('hist_static/visible')[cam]
        mat=[]
        for tag in ('plus','minus'):
            prev=read('hist_static/checked')[cam][tag]
            cost=x['matrix'][cam][tag]
            w=F(prev['signal'])**2/F(prev['score2'])
            v=F(base[tag]['lower'])**2/F(base['norm']['upper'])
            assert F(prev['signal'])>0 and F(base[tag]['lower'])>0
            assert str(w)==cost['w'] and str(v)==cost['v2']
            debit=(dec(w)*(D(6)/5).sqrt()+dec(v))**2
            assert dec(cost['charge'])<=debit<dec(cost['charge'])+D('2e-24')
            a=D(read('hist_scale/scale')[cam][tag]['actual_fourth'])
            mat.append((a-debit).sqrt())
            close(mat[-1],cost['matrix'])
        ans=x['rows'][cam]
        assert ans['width']==1024
        prices=[]
        for row in ans['terms']:
            total,i,instant,h,xx,dd=history(cam,dec(row['alpha']),*mat,norm)
            assert i==row['worst']
            for v,q in zip((total,instant,h,xx,dd),('total','now','history','x','d')):
                close(v,row[q])
            prices.append((total,row))
        c,row=min(prices,key=lambda z:z[0])
        assert row==ans['best']
        vals=m['fees'][cam]
        assert vals['best']==row
        prices={}
        for tag,cost in read('tail_visible/checked').items():
            if tag=='residual':continue
            rate=D('.016')*(D(cost['JS_factor'])*c+D(cost['tail_rate']))
            close(rate,vals['upper_by_cut'][tag])
            prices[tag]=rate
        cut=min(prices,key=prices.get)
        assert cut==vals['cut']
        close(prices[cut],vals['KL_upper'])
        assert int((D('.6')*D(4).ln()/prices[cut]).to_integral_value(rounding=ROUND_CEILING))==vals['necessary_restarts_20pct']
        table=m['camera_KL_nats'][cam]
        base=old['movie']['camera_KL_nats'][cam]
        assert all(table[k]==base[k]for k in ('step','I_0_start','I_h_start'))
        assert table['I_0_ss'][0]==base['I_0_ss'][0]and table['I_0_ss'][1]==vals['KL_upper']
        for tag,a,b in [('initial','I_0_ss','I_0_start'),('step','I_0_start','I_h_start'),('direct','I_0_ss','I_h_start')]:
            lo,hi=map(D,table[tag])
            assert lo<=D(table[a][0])-D(table[b][1]) and D(table[a][1])-D(table[b][0])<=hi
        costs[cam]=list(map(D,table['I_0_ss']))
    A,B=costs.values()
    lo=A[0].ln()-2*B[1].ln()
    hi=A[1].ln()-2*B[0].ln()
    d=m['ss_contrast']
    assert D(d['R'][0])<=lo<=hi<=D(d['R'][1]) and hi-lo<=D(d['width_upper'])
    return {'cameras':{c:str(v[1])for c,v in costs.items()},'range':[str(lo),str(hi)],'width':str(hi-lo)}
if __name__=='__main__':
    assert __debug__
    data=main()
    print(json.dumps(data,indent=1))
    path=here/'audit.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(path.read_bytes())
