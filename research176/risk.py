from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research168/even.py').read_text().split('print(even')[0])
from math import comb
def odd(n,rho):
 p=(1-iv.sqrt(1-rho*rho))/2
 return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(n//2+1,n+1))
def boundrisk(u):
 for n in range(107,112):
  print(n,(odd if n%2 else even)(n,1-R(u)))
if __name__=='__main__':
 boundrisk('.00323')
