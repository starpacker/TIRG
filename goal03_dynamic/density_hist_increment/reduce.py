from graph import *
def reduction(c,s,a):
    data=json.loads((here/(tag(c,s)+'.json')).read_bytes())
    ops=json.loads((here/('op'+tag(c,s)+'.json')).read_bytes())[0]
    basis=[0]*343;N=[0]*49
    den=10**7
    a.run.argtypes=[ct.c_void_p]*3
    a.run.restype=ct.c_uint64
    for i,j,k,v in data:
        z=-((-v*fac(i)*fac(j)*den)//10**32)
        basis[49*i+7*j+k]=z
        basis[49*j+7*i+k]=z
    for i,row in enumerate(ops):
        for j,v in enumerate(row):
            N[7*i+j]=-((-F(v)*den*fac(i))//1)
    buf=ct.create_string_buffer(19*16)
    n=a.run(struct.pack('<343Q',*basis),struct.pack('<49Q',*N),buf)
    assert n==22393101,n
    vals=[F(int.from_bytes(buf.raw[16*i:16*i+16],'little')*64,den**4)for i in range(19)]
    return sum(vals)
if __name__=='__main__':
    with native('reduce.c')as a:
        for c in 'AB':
            for s in (1,-1):
                if not (here/('op'+tag(c,s)+'.json')).is_file():continue
                print(c,s,M.out(reduction(c,s,a)))
