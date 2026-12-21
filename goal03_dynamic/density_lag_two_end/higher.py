from move import setup, endhome, read, key, aggregate, np, sys, json
sys.path.insert(0,str(endhome.parent/'density_move_p'))
from pweight import Move,reprice
def generate():
    earlier=json.loads((endhome/'move.json').read_bytes())['rows']
    data={}
    for t,E,weighted in setup():
        a=Move(*key(t),E,weighted)
        y=reprice(a)
        data[t]=np.minimum(y,earlier[t]).tolist()
    return dict(total=aggregate(data,lambda _:True),rows=data)
if __name__=='__main__':print(json.dumps(generate(),indent=1))
