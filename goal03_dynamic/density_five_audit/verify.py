"""Independent J5 propagation checks. All commands are read-only."""
import ledger,direct_gram,json,sys
def run():
    ans=dict(grams=direct_gram.run(),price=ledger.verify())
    if '--full' in sys.argv:
        # Use a fresh interpreter because both upstream suites use short module names.
        import subprocess
        raw=subprocess.check_output([sys.executable,'-B','-X','utf8',str(ledger.here/'frame.py')])
        ans['frames']=json.loads(raw)
    return ans
if __name__=='__main__':print(json.dumps(run(),indent=1))
