"""Exact integer translation characters for frozen A/B camera representatives.
No trajectory, physical parameters, or arrow estimates read.
"""
from pathlib import Path
import itertools,json,math
here=Path(__file__).resolve().parent
def run():
    d=json.loads((here/'field_static_camera_design_audit.json').read_text());out=[]
    for row in d['rows']:
        # design audit represents three listed modes plus their conjugates.
        k=[tuple(a)for a in row['modes'][:3]];assert all(v[2]==0 for v in k)
        assert [tuple(a)for a in row['modes'][3:]]==[tuple(-x for x in a)for a in k]
        det=lambda a,b:a[0]*b[1]-a[1]*b[0]
        assert abs(det(k[0],k[1]))==1
        q=[det(k[1],k[2]),det(k[2],k[0]),det(k[0],k[1])]
        v=math.gcd(*q);q=[x//v for x in q]
        assert all(sum(q[j]*k[j][i]for j in range(3))==0 for i in range(3))
        n0=sum(abs(x)for x in q);checks=[]
        for degree in range(1,9):
            valid=[]
            for a in itertools.product(range(-degree,degree+1),repeat=3):
                norm=sum(map(abs,a))
                if norm>degree or (degree-norm)%2:continue
                if any(sum(a[j]*k[j][i]for j in range(3))for i in range(3)):continue
                assert any(tuple(c*x for x in q)==a for c in range(-degree,degree+1));valid.append(a)
            checks.append(dict(degree=degree,n_distinct_net_charges=len(valid),nonneutral=sum(any(a)for a in valid)))
        out.append(dict(camera=row['camera'],representatives=k,primitive_relation=q,min_nonneutral_degree=n0,first_two_det=det(k[0],k[1]),sign_shift_mod_2pi='pi' if sum(q)%2 else 'zero',degree_1_to_8=checks))
    assert [x['min_nonneutral_degree']for x in out]==[4,3]
    (here/'camera_closure_character_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
