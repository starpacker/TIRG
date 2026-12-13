for i in [104,110]:
 a=np.load(root/'research072'/('movie%d.npz'%i))['A'][76]
 def value(x,y):
  return sum(F(v)*x**m*y**n for (m,n),v in np.ndenumerate(a))
 x=F('2.25')
 assert value(x,x)<0<value(x,x+F('.45'))
 print(i,float(value(x,x)),float(value(x,x+F('.45'))))
