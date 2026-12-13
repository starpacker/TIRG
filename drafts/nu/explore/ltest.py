from math import *
def J(x):return max(0,(1e7*x/64)**.25-12.4)**2/7
for x in [.12,.2,.3,.4,.5,.6,.8,1,1.2,1.5,2,2.5,3,4,5,6,8,10,12,14,16,20,24,32,40,48,64,80,100]:
 j=J(x)
 print(x,*(round(i,3) for i in [j, (sqrt(j)-sqrt(x))**2,2*x-(max(0,sqrt(j)-2*sqrt(x)))**2]))
