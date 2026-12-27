from job import *
def slow(h0,ds=.05,dc=.06,T=.003,W0=20,W1=44,H=14,dW=3,rs=100,rc=300,hold=200,wc=6,rr=400,dk=.03,xk=None,axis='x',c=(0,0)):
    """pull the whirl out with a widening window, cut over the hole while both halves are held, release"""
    g=lambda x,y,a,b,v:(c[0]+x,c[1]+y,a,b,v) if axis=='x' else (c[0]+y,c[1]+x,b,a,v)
    ph=[];W=W0
    while W<W1: ph.append((rs,0,T,[g(0,0,W,H,h0-ds)])); W+=dW
    ph.append((rs,hold,T,[g(0,0,W1,H,h0-ds)]))
    xk=xk or W1*.62; wk=W1-xk
    ph.append((rc,hold,T,[g(-xk,0,wk,H,h0-dk),g(xk,0,wk,H,h0-dk),g(0,0,wc,200,h0+dc)]))
    ph.append((rr,300,T,[]))
    return ph
