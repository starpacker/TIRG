"""Read-only independent smoke tests, without regenerating the large upstream expansion."""
import equal,moving,orientation,json
def run():
    out=dict(terms=equal.compare(),original=equal.endpoints(),moving=moving.run(),orientation=orientation.run())
    print(json.dumps(out,indent=1))
if __name__=='__main__':run()
