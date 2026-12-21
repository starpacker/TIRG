"""Replace only the rank-seven mass in the archived control curve."""
from solve7 import base,F,S,record
from control6 import load,price
from control import out
def mass(cam,tag):
    y=load('density_hist_seven/'+cam)
    row=y[tag]
    assert len(row['nums'])==32 and min(row['nums'])>=0
    v=F(sum(row['nums']),3*S**4)
    assert v==F(row['mass'])
    return v
def account(cam,tag):
    row=load('density_hist_six/curve')[cam][tag]
    old=load('density_hist_energy/rotated')[cam][tag]
    old7=16*F(old['by_degree'][7])
    net=mass(cam,tag)
    diff=old7-net
    assert diff>0
    values=row['values']
    for line in values:
        line[2]=str(F(line[2])-diff)
        assert F(line[2])>0
    note=price(cam,tag,state=row)
    note.update(old7=out(old7),new7=out(net),high8=out(F(row['high'])-old7))
    return note
if __name__=='__main__':
    table={cam:{tag:account(cam,tag)for tag in ('plus','minus')}for cam in 'AB'}
    print(table)
    record('checked',table)
