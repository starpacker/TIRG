from wick import *
if __name__=='__main__':
    print(json.dumps([{p:str(F(ceil(v*10**18),10**18)) for p,v in tab.items()}
                 for tab in (force_moments(),n_moments(),*b_moments())],indent=2))
