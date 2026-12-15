"""Run independent checks after a completed cold work directory exists."""
from pathlib import Path
import sys,subprocess,shutil,json,hashlib,time
from guard import cap_cpus

here=Path(__file__).resolve().parent

def main(work,wait):
    cap_cpus()
    assert work.is_dir() and work.name.startswith('tirg22_cold_')
    finish=work/'complete.json'
    if wait:
        deadline=time.monotonic()+7200
        while not finish.is_file() and time.monotonic()<deadline:
            time.sleep(8)
    assert finish.is_file()
    output=json.loads(finish.read_text())['outputs']
    for f,sha in output.items():
        assert hashlib.sha256((work/'goal03r22'/f).read_bytes()).hexdigest()==sha
    if not (here/'complete.json').exists():shutil.copyfile(finish,here/'complete.json')

    def invoke(file,*cmd):
        name=work/file
        assert not name.exists()
        print(file,'begin',time.ctime(),flush=True)
        with name.open('xb') as stream:
            subprocess.run([sys.executable,'-B','-X','utf8','-u',str(here/cmd[0]),*cmd[1:]],
                           cwd=work,stdout=stream,check=True)
        if not (here/file).exists():shutil.copyfile(name,here/file)
        print(file,'done',time.ctime(),flush=True)

    # Do not open any historical output until both cold and guard computations finish.
    invoke('guard.txt','guard.py',str(work))
    guard=next(work.glob('guard_*/guard.npz'))
    invoke('checked.json','check.py',str(work/'goal03r22/strong.npz'),str(guard))
    invoke('direct.json','verify.py',str(work))
    invoke('comparison.json','verify.py',str(work),'--compare')

if __name__=='__main__':
    main(Path(sys.argv[1]).resolve(),'--wait' in sys.argv)
