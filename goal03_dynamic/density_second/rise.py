"""Increment on rank seven induced by the second rank-six test."""
from refine import *
def run(work):
    api=load7(work)
    try:
        start(api)
        t=bytearray()
        for H,z in recover().items():
            v=z*500//c.rate(H)
            t.extend(record.pack(H,v.to_bytes(16,'little',signed=True)))
        size=put(api,bytes(t),6)
        ans=evaluate(emit7(api,size))
    finally:
        api.done7()
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
    E=F(json.loads((folder.parent/'density_high/summary.json').read_bytes())['bands']['144']['energy'])
    ans['physical']=root(E*F(ans['negative'])**2)
    return ans
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
