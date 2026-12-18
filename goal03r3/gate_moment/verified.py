"""Read NPZ SHA as raw bytes, preserving the pre-scan frozen arithmetic."""
import scan_moment as scan
import hashlib,sys
def verify():
    assert __debug__
    path=scan.here/'freeze.sha256'
    lines=path.read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(lines).hexdigest()=='5c6b11c86b846a9b30f85554177fd0e5f45840b5cac48e37686535ef642d7527'
    for row in lines.decode('ascii').splitlines():
        sig,name=row.split()
        raw=(scan.here/name).read_bytes()
        if not name.endswith('.npz'):raw=raw.replace(b'\r\n',b'\n')
        assert hashlib.sha256(raw).hexdigest()==sig,name
scan.frozen=verify
import price_moment as price
price.frozen=verify
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--raw'],['--hash'])
    verify()
    if '--raw' in sys.argv:scan.run()
    if '--hash' not in sys.argv:print('dynamic',price.evaluate())
