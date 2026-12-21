"""Jointly budget the mixed linear term and a part of the gradient displacement."""
from control import h,K,q,F,build,fmt,here,json
adj=h.adj
originalD=adj.D[:]
def shifted(rows,r,H,d):
    adj.cols=(0,)
    adj.table={'rows':rows}
    adj.H=H
    adj.h=H/50
    adj.d=d
    adj.D=[v-r*k for v,k in zip(originalD,K)]
    adj.J=[v-H/50*((F('1.529')+1/d)*k if k else d) for v,k in zip(adj.D,K)]
    assert min(adj.J)>0
    adj.ratio=max(x/y for x,y in zip(q,adj.J))
    return adj.price()
from traces import oriented
from weighted_control import weights

def joint(p,diag,three,r):
    T=F('.086788')
    slope=intercept=0
    # Tangent to each remaining power at a common fraction of its maximum.
    for key,(cost,eps) in p['higher'].items():
        if key=='3':cost,eps=three['upper'],three['eps']
        power={'-2':1,'2':F(1,2),'n3j2':F(1,2),'n3j3':F(1,2),'3':F(3,8)}.get(key,0)
        e=F(eps)*F('.247')**2
        z=F('.92')
        # y^power at y=z^8. All powers here are multiples of 1/8.
        m=8*power
        assert int(m)==m
        a=F(cost)*power*z**(int(m)-8)/(T+e)
        slope+=a
        intercept+=a*e+F(cost)*(1-power)*z**int(m)
    t=r/(2*slope)
    n=10**6
    first=(F(diag['intercept'])/(2*t)+F(diag['quadratic'])*t*n*n/2+
           (F(diag['R1_center'][1])+F(diag['delta_N2_correction']))*n)
    return dict(t_upper=fmt(t,-1),slope=fmt(slope,-1),linear_plus_gradient=fmt(first,-1),
                higher_minus_gradient=fmt(intercept,-1),
                upper=fmt(F(p['gamma_corrected'])+intercept+first,-1))

def main():
    feedback=json.loads((here.parent/'hodge'/'sensor.json').read_bytes())
    plain=json.loads((here/'full.json').read_bytes())
    sensor=json.loads((here/'weighted.json').read_bytes())
    out={}
    for tag in ('full','A','B'):
        if tag=='full':
            p=plain
            w=[F(1)]*123
        else:
            p=sensor[tag]['trial']
            w,_,_,t,_=weights(feedback[tag])
        rows,const,a=build(w)
        assert all(p[k]==v for k,v in a.items())
        r,H,d=F('.19'),F('14'),F('1.67')
        diag=shifted(rows,r,H,d)
        three=oriented(rows)
        y=joint(p,diag,three,r)
        out[tag]=dict(r=str(r),H=str(H),d=str(d),oriented=three,combined=y,
           mixed={k:diag[k] for k in ('R1_center','delta_N2_correction','intercept','quadratic',
                'max_q_over_J','quadratic_tail')})
        if tag!='full':out[tag]['KL_upper']=fmt(F(y['upper'])+t,-1)
    return out
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
