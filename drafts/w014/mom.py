exec(open("tensor.py").read().split("def norm")[0])
q=1+t
G=np.sum((K[i]*K[j]).sum(1)**2/q[i]/q[j])
print(G, 4*G, sum(t/q),sum(1/q))
