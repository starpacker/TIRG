"""Recompute with *new* secret trials in isolated temporary directories.
Usage: python replay.py [field lab t8 t4 pulse middle remaining | all] [--cache DIR] [--fetch]
Default checks: public packet integrity, mathematical controls, aggregate arithmetic.
"""
import argparse, hashlib, sys, tempfile, shutil, subprocess, csv, json, re, os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
PACKETS=['field','lab','t8','t4','pulse','middle','remaining']
def run(d,*cmd):
    subprocess.run(list(cmd),check=True,cwd=d)
def load(d,f):
    return json.loads((d/f).read_text())
def check():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        md,n=line.split('  ',1)
        assert hashlib.sha256((ROOT/n).read_bytes()).hexdigest()==md,n
    for f in ROOT.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text()):
            if '://' not in link:assert (ROOT/link.split('#')[0]).exists(),(f,link)
    for k in ['field','pitot','sound','electric','t8','t4','pulse','early','middle','remaining']:
        ids=[int(r['id']) for r in csv.DictReader((ROOT/(k+'_pred.csv')).open())]
        assert ids==list(range(load(ROOT,k+'_commit.json')['n']))
    assert len(load(ROOT,'clock_pred.json'))==4
    for k in ['t8','t4']:
        q=load(ROOT,k+'_result.json')
        for test in ['bit_tri','bit_line','raw_line']:
            a=q[test]
            assert [sum(v) for v in zip(*a['by_f'])]==[a['asc'],a['desc']]
        for method,n in q['power_hits'].items():
            assert sum(g['powerpoints'][method]['ratio']>=.8 for g in q['groups'])==n
    assert sum(load(ROOT,'field_result.json')['counts'].values())==2536
    m,r=(load(ROOT,k+'_audit.json')['overall'] for k in ['middle','remaining'])
    c=load(ROOT,'combined.json')
    assert m['n']+r['n']==c['n'] and m['P_n']+r['P_n']==c['power_n']
    for key,f in [('auto','auto'),('fix3','N3'),('fix4','N4'),('spectrum','bit_spectrum')]:
        assert m[f]+r[f]==c[key]['rpm']
        assert sum(g['P_hits'] if key=='auto' else g['power_methods'][key] for g in [m,r])==c[key]['power']
    for j,k,n in [('speed_pair','rpm','n'),('power_pair','power','power_n')]:
        pair=c[j]
        assert sum(pair.values())==c[n]
        assert pair['both']+pair['event_only']==c['auto'][k]
        assert pair['both']+pair['spectral_only']==c['spectrum'][k]
    run(ROOT,sys.executable,'checks.py')
    from skip import verify
    verify()
    print('Public checks passed. The original random permutations and coins are not public.',flush=True)
ARCHIVES={'field':[('8230330','B1_CL4_20.csv','B1_CL4_20.csv')],
 's3':[('18892811','STAGE III.'+ext,'S3.'+ext) for ext in ['zip','xlsx']],
 'early':[('18892811','STAGE I.'+ext,'S1.'+ext) for ext in ['zip','xlsx']],
 'middle':[('18892811','STAGE II.'+ext,'S2.'+ext) for ext in ['zip','xlsx']]}
LENGTHS={'B1_CL4_20.csv':2759263180,'S1.zip':469380761,'S2.zip':1710223220,'S3.zip':675313991,
    'S1.xlsx':34192,'S2.xlsx':67020,'S3.xlsx':43619}
def ranged(src,target):
    # Large Stage II responses may be truncated. Archive MD5 is checked by pulse_source.
    from audio_source import chunk
    size=LENGTHS[target.name]
    tmp=target.with_suffix('.partial')
    with tmp.open('wb') as out:
        for start in range(0,size,48000000):
            out.write(chunk(src,start,min(size,start+48000000)-1))
    assert tmp.stat().st_size==size
    tmp.replace(target)
def fetch(d,cache,kind):
    for name in {'field':['field'],'pulse':['s3','early'],'middle':['middle']}.get(kind,['s3']):
        for rec,src,dst in ARCHIVES[name]:
            target=cache/dst
            if target.exists():
                if target.stat().st_size!=LENGTHS[dst]:raise ValueError('Incorrect cached length: '+str(target))
                continue
            src=src.replace(' ','%20')
            for url in [f'https://zenodo.org/api/records/{rec}/files/{src}/content',
                        f'https://zenodo.org/records/{rec}/files/{src}']:
                tmp=target.with_suffix('.partial')
                if not subprocess.call(['curl','-fsSL','--retry','2',url,'-o',str(tmp)]) and tmp.stat().st_size==LENGTHS[dst]:
                    tmp.replace(target)
                    break
            else:
                if rec!='18892811':raise OSError(dst)
                ranged(src,target)
    if kind=='lab':run(d,sys.executable,'audio_source.py')

def replay(cache,kind,online,joint=None):
    # Program-private inputs are regenerated and erased with the temporary directory.
    with tempfile.TemporaryDirectory(prefix='TIRG-check-') as td:
        d=Path(td)
        for mask in ['*.py','*.sh']:
            for p in ROOT.glob(mask):shutil.copy(p,d/p.name)
        (d/'data').symlink_to(cache,target_is_directory=True)
        if online:fetch(d,cache,kind)
        def sh(cmd,*args):run(d,'sh',cmd+'.sh',*args)
        def py(cmd,*args):run(d,sys.executable,cmd+'.py',*args)
        def compare(f,*keys):
            a,b=load(ROOT,f+'.json'),load(d,f+'.json')
            if keys:
                for k in keys:assert a[k]==b[k],(f,k,a[k],b[k])
            else:assert a==b,f
        if kind=='field':
            sh('blind','field')
            for p in ['score_field','compare_field','field_check','skip']:py(p)
            for p in ['field_result','comparison','field_audit','skip']:compare(p)
        elif kind=='lab':
            for p in ['sound','pitot','electric']:sh('blind',p)
            py('score_lab')
            compare('missing')
            compare('lab_result','run','stopped','negative_T','electric_on','electric_off','electric_signed','electric_negative')
            for k in ['pitot','sound']:
                a,b=[load(p,'lab_result.json')[k] for p in [ROOT,d]]
                # Peak-based power selection can include ties resolved by anonymous ID.
                assert a['arrows']==b['arrows']
                for m in a['scores']:
                    for u in ['off_correct','moves','rpm_hits','complete']:
                        assert a['scores'][m][u]==b['scores'][m][u]
        elif kind in ['t8','t4']:
            sh('blind',kind)
            if kind=='t4':sh('clock')
            py('score_'+kind)
            compare(kind+'_result')
            if kind=='t4':
                for k in ['tri','linear']:
                    a,b=[load(p,'clock_result.json')[k] for p in [ROOT,d]]
                    for u in ['correct','strong','assignment','direct','better']:
                        assert a[u]==b[u]
        elif kind=='pulse':
            for p in ['early','pulse']:sh('pulse',p)
            py('score_pulse')
            for p in ['early','pulse']:
                py('pulse_audit',p)
                compare(p+'_result','n','n_all','both_directions','spacing','power_hits','pulse_pass','energy_pass',
                       'count3_hits','count4_hits','raw_welch','bit_welch','pick_ok')
                compare(p+'_audit','thresholds','transitions')
        elif kind in ['middle','remaining']:
            sh('pulse',kind)
            py('pulse_audit',kind)
            compare(kind+'_audit','thresholds','transitions')
            a,b=[load(p,kind+'_audit.json')['overall'] for p in [ROOT,d]]
            for k in a:assert a[k]==b[k],k
            if joint is not None:
                shutil.copy(d/'private'/(kind+'_audit.csv'),joint)
                if all((joint/(j+'_audit.csv')).exists() for j in ('middle','remaining')):
                    for j in ('middle','remaining'):shutil.copy(joint/(j+'_audit.csv'),d/'private')
                    py('combined')
                    compare('combined')
                    py('ablate')
                    compare('ablation')
                    py('balance')
                    compare('balance')
                    print('Combined paired comparison verified',flush=True)
        print(kind,'new-key replay passed',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('packets',nargs='*')
    p.add_argument('--cache',default=str(ROOT/'data'))
    p.add_argument('--fetch',action='store_true')
    a=p.parse_args()
    check()
    cache=Path(a.cache).resolve()
    with tempfile.TemporaryDirectory(prefix='TIRG-pair-') as td:
        for k in PACKETS if a.packets==['all'] else a.packets:
            if k not in PACKETS:p.error('Unknown packet: '+k)
            cache.mkdir(parents=True,exist_ok=True)
            replay(cache,k,a.fetch,Path(td))
