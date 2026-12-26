"""Shifted transfer bins for the internal Fourier index of a Wick two-form action."""
from importlib.util import spec_from_file_location,module_from_spec
import sys
spec=spec_from_file_location("rank6_exact", "rank6_exact.py");r=module_from_spec(spec);sys.modules["rank6_exact"]=r;spec.loader.exec_module(r)
from rank6_exact import *
import ctypes as ct
def setup():
    src=(here/'rank6_exact.c').read_text()
    src=src.replace('static I PB[7][7][NB],TB[7][7][NB];','static I PB[7][7][NB],TB[7][7][NB],SB[7][NB]; static int current_in;')
    src=src.replace('REQUIRE(*cell<((I)1<<124));*cell+=m;','REQUIRE(*cell<((I)1<<124));*cell+=m; if(kind==2){int b=coord[OFFSET+sums[j]+w[current_in]];REQUIRE(b>=0&&b<NB);I *sc=&SB[lens[j]][b];REQUIRE(*sc<((I)1<<124));*sc+=m;}')
    src=src.replace('rc=massadd(t,d-1,size,z,2);','current_in=h[j];rc=massadd(t,d-1,size,z,2);')
    src+='\nAPI int extract_shift(I*o){memcpy(o,SB,sizeof(SB));memset(SB,0,sizeof(SB));return 0;}\n'
    dest=here/'shifted_action.c';dest.write_text(src);dll=here/'shifted_action.so'
    subprocess.run(['cc','-O3','-shared','-fPIC',str(dest),'-o',str(dll)],check=True)
    a=ct.CDLL(str(dll));P=ct.c_void_p;t=ct.c_int
    a.init.argtypes=[P]*3;a.prepare.argtypes=[t,P,P];a.run.argtypes=[t,P,P];a.aux.argtypes=[t,P,P];a.extract_shift.argtypes=[P]
    assert a.init(ip(encode(h)for h in vectors),ip(int(500*hd.q[h])for h in vectors),b''.join(g[:123]for g in group))==0
    assert a.prepare(11592,entries(),ip(generate()))==0
    return a
def main():
    a=setup();print('initialized',flush=True)
    for d in (6,5):
        b,p,t,s=[ct.create_string_buffer(7*2048*16)for _ in range(4)];counts=(ct.c_int64*2)()
        start=time.time();assert a.run(d+1,b,counts)==0;assert a.aux(d,p,t)==0;assert a.extract_shift(s)==0
        stats=er.read('density_phase_audit/counts');assert counts[:]==[stats[k][d+1]for k in ('orbit','oriented')]
        T=readbuf(t,d-1);S=readbuf(s,d-1)
        assert T==json.load(open(here/f'exact_rank{d}.json'))['T']
        for row0,row1 in zip(S,T):assert sum(m for k,m,o in row0)==sum(m for k,m,o in row1)
        (here/f'shifted_rank{d}.json').write_text(json.dumps(S,separators=(',',':')))
        print(d,counts[:],len(S[0]),time.time()-start,flush=True)
    a.release()
if __name__=='__main__':main()
