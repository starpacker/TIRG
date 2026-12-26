"""Per internal-shell tensor moment split of T4 (deterministic outward grid)."""
from importlib.util import spec_from_file_location,module_from_spec
import sys
spec=spec_from_file_location("rank6_exact", "rank6_exact.py");r=module_from_spec(spec);sys.modules["rank6_exact"]=r;spec.loader.exec_module(r)
from rank6_exact import *
import ctypes as ct
from collections import defaultdict
def setup():
    # reproduce original native source, then add a shell-stamped exact tensor mass.
    a=r.compile();a.release()
    src=(here/'rank6_exact.c').read_text()
    src=src.replace('static I PB[7][7][NB],TB[7][7][NB];','static I PB[7][7][NB],TB[7][7][NB],SB[10][7][NB]; static int current_shell;')
    src=src.replace('REQUIRE(*cell<((I)1<<124));*cell+=m;','REQUIRE(*cell<((I)1<<124));*cell+=m; if(kind==2){I *sc=&SB[current_shell][lens[j]][g];REQUIRE(*sc<((I)1<<124));*sc+=m;}')
    src=src.replace('rc=massadd(t,d-1,size,z,2);','current_shell=(s[h[j]]-1487)/4500; REQUIRE(current_shell>=0&&current_shell<10&&s[h[j]]==1487+4500*current_shell); rc=massadd(t,d-1,size,z,2);')
    src+='\nAPI int extract_shells(I*o){memcpy(o,SB,sizeof(SB));memset(SB,0,sizeof(SB));return 0;}\n'
    dest=here/'shell_action.c';dest.write_text(src);dll=here/'shell_action.so'
    subprocess.run(['cc','-O3','-shared','-fPIC',str(dest),'-o',str(dll)],check=True)
    a=ct.CDLL(str(dll));P=ct.c_void_p;t=ct.c_int
    a.init.argtypes=[P]*3;a.prepare.argtypes=[t,P,P];a.run.argtypes=[t,P,P];a.aux.argtypes=[t,P,P];a.extract_shells.argtypes=[P]
    assert a.init(ip(encode(h)for h in vectors),ip(int(500*hd.q[h])for h in vectors),b''.join(g[:123]for g in group))==0
    assert a.prepare(11592,entries(),ip(generate()))==0
    return a
def main():
    a=setup();print('initialized',flush=True)
    for d in (6,5):
        b,p,t=[ct.create_string_buffer(7*2048*16)for _ in range(3)];s=ct.create_string_buffer(10*7*2048*16);counts=(ct.c_int64*2)()
        start=time.time();assert a.run(d+1,b,counts)==0;assert a.aux(d,p,t)==0;assert a.extract_shells(s)==0
        stats=er.read('density_phase_audit/counts');assert counts[:]==[stats[k][d+1]for k in ('orbit','oriented')]
        S=[readbuf(ct.create_string_buffer(s.raw[j*7*2048*16:(j+1)*7*2048*16]),d-1) for j in range(10)]
        T=readbuf(t,d-1)
        for l,row in enumerate(T):
            D=defaultdict(int)
            for sh in S:
                for k,m,o in sh[l]:D[tuple(k)]+=m
            assert dict(D)=={tuple(k):m for k,m,o in row}
        prior=json.load(open(here/f'exact_rank{d}.json'));assert T==prior['T']
        (here/f'shells_rank{d}.json').write_text(json.dumps(S,separators=(',',':')))
        print(d,counts[:], [float(F(fac(d-1)*sum(m for k,m,o in sh[0]),1<<104))for sh in S],time.time()-start,flush=True)
    a.release()
if __name__=='__main__':main()
