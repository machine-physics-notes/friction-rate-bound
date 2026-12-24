from core import *
import time
# solver validation: tiny g vs Reeb-tree Ql, large g vs Qh, N,K convergence
for v,f in [([1,0],[1,0]),([0,0,1,0],[0,1]),([.7,.3,-1.1,.6,.4,.2],[.3,1,.5,-.4]),([2,0,2.5,1],[1,.5])]:
    c=Circ(v,f);t=time.time();L=c.Ql()
    print(v,f,'Qh',round(c.Qh,6),'Ql',L,'Ql fine',c.Ql(120,6000),' gQ at g=.1,.03,.01:',[round(g*c.Q(g),5) for g in(.1,.03,.01)],'Q/g at 100',c.Q(100)/100, 'conv',c.Q(.3),c.Q(.3,N=300),Circ(v,f,30).Q(.3), round(time.time()-t,1))
    for g in(.1,.5,1,2,5): print('   g',g,'Q',c.Q(g),'ratio to C1 bound',c.Q(g)/(g*c.Qh+L/g))
c=Circ([0,0],[1,0]);print('flat: Qh',c.Qh,'Q(.05)',c.Q(.05,N=1500),'ballistic',np.sqrt(np.pi/2)/2)
