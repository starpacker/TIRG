"""Inflate cheap LP proposals to obtain exact certificates."""
from check import *
def run():
    s=json.loads((here/'proposed.json').read_bytes())
    output={}
    for k,rows in s.items():
        output[k]={}
        for p,row in rows.items():
            for j in (.02,.04,.08,.13,.19,.28,.40,.6,1):
                u=dict(A=str(round(row['A']*(1+2*j),7)),B=str(round(row['B']*(1+j),7)),
                    weights=[[n,str(b),str(e),str(c),str(round(x*(1+j),12))]
                            for n,b,e,c,x in row['weights'] if x>1e-8])
                try:q=prove(int(k),int(p),u)
                except AssertionError as e:
                    err=e
                    continue
                print(k,p,j,q['velocity2'],flush=True)
                output[k][p]=u
                break
            else:print('failed',k,p,err,flush=True)
    (here/'params.json').write_text(json.dumps(output,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
