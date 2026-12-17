"""Conditional T4 sensitivity only. Units passed into quote are 1e-9 RMS."""
from quote import quote,static
def main():
    rows=static()
    for even,odd in [(0,0),(150000,0),(0,260000),(150000,150000),(150000,260000),(260000,260000)]:
        print('Hypothetical input only. No weakdual confidence bound is inferred.')
        quote(even,odd,rows=rows)
if __name__=='__main__':main()
