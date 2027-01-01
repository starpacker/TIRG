"""Render all individual outcomes (including failures) from frozen.py."""
import csv
import json
import sys
from pathlib import Path
import frozen as f

def render(group, out):
    grid = json.loads((out / (group + '_grid.json')).read_text())
    summary = json.loads((out / (group + '_summary.json')).read_text())
    with (out / (group + '_all.csv')).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(('id','source','frames','ties','pass','all_passing_k','best_k','lambda',
            'rho_h','rho_2h','T_none','T_once','T_twice','B_none','B_once','B_twice','T_logE','B_logE','reason'))
        for n, r in enumerate(grid,1):
            a = [group+str(n).zfill(2),r['file'].split('/')[-1],r.get('frames',''),r.get('ties',''),
                 int(bool(r['choices'])),' '.join(map(str,r['choices']))]
            b = r.get('best')
            if b:
                i = b['index']
                a += [b['k'], f.LAM[i], b['pair'][2], b['pair2'][2], *b['hist'][0], *b['hist'][1],
                      b['logs'][0][i], b['logs'][1][i], '' if b['passed'] else 'below cutoff']
            else:
                a += ['']*12 + [r.get('failed','no pair compatible')]
            writer.writerow(a)
    assert sum(bool(r['choices']) for r in grid) == summary['passes']

if __name__ == '__main__':
    render(sys.argv[1],Path(sys.argv[2] if len(sys.argv)>2 else 'out'))
