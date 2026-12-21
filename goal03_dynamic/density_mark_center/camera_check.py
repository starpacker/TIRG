"""Joint budget for the reverse labels in shells K=9,18,45."""
from check import *
def run(space,solve):
    m=s.read('density_mark_center/camera')
    k=F(m['k']);w=F(m['weight'])
    assert k==F(s.read('density_current_delta/form2')['B_upper'])/288 and m['shells']==[9,18,45]
    assert w==F('1.35') and F(m['alpha'])==(1-F('.6075'))/k-1
    quad,error,correction,total,y=solution(m,space,solve,'camera_answer')
    N=F(m['N_g'])+total/(2*k*w)
    old=s.read('density_mark_center/mass_checked')
    dual=F(s.read('density_mark_center/checked')['dual'])
    fee=root(dual*F(up(N)))
    return dict(direct=m['direct'],quadratic=up(quad),linear_residual=up(error),inverse=up(correction),
        total=up(total),N_g=m['N_g'],N_camera=up(N),solution_scale=X,dual=up(dual),joint_current=up(fee),
        sigma=old['sigma'],T_ball=old['T_ball'],T_center=old['T_center'],
        history=up(fee+F(old['T_ball'])+F(old['T_center']))),y
if __name__=='__main__':
    result,y=run(Path(sys.argv[1]),'--solve'in sys.argv)
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        for name,data in [('camera_checked',result),('camera_answer',y)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(data,f,indent=1 if name=='camera_checked'else None);f.write('\n')
    else:assert result==s.read('density_mark_center/camera_checked')
