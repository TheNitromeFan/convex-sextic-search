"""Classify the 16-variable restriction. It is SOS, and is not SOS-convex."""
from verify_slice import (six,check,P,G,combinations_with_replacement,product,Counter,prod,
                    factorial,Path,json,np,F,lcm)
from exact import pd

def canonical(rows,pure):
    def encode(v):
        x=sorted(v if pure else v[:4])
        if not pure:x+=sorted(v[4:])
        return tuple(x)
    t=tuple(int(i) for i in rows)
    return min(encode([(i if not swap else i//4+4*(i%4))^mask for i in t])
               for swap,mask in product((0,1),(0,3,12,15)))

def grouping(pure):
    O={}
    for x in combinations_with_replacement(range(16),3 if pure else 2):
        for y in ([()] if pure else [(i,) for i in range(16)]):
            s=x+y
            a,b=sum(i//4 for i in s),sum(i%4 for i in s)
            if a<=b<=4:O.setdefault((a,b),[]).append(s)
    groups=[];allkeys=set()
    for key,words in sorted(O.items()):
        i,j=key
        mult=4*(2 if i!=j else 1)
        A={}
        for p,u in enumerate(words):
            for q,v in enumerate(words[:p+1]):
                z=tuple(15-l for l in v)
                h=canonical(u+z if pure else u[:2]+z[:2]+(u[2],z[2]),pure)
                A[p,q]=h
                allkeys.add(h)
        groups.append((mult,words,A))
    return groups,{w:k for k,w in enumerate(sorted(allkeys))}

def moment_polynomial(pure,index):
    R,c=six()
    t=P[R].T
    v=np.zeros(len(index),dtype=object)
    for i in (range(1) if pure else range(15)):
        if pure:s=t
        else:
            from itertools import combinations
            p,q=list(combinations(range(6),2))[i]
            s=np.vstack((np.delete(t,(p,q),axis=0),t[[p,q]]))
        # Pack first to avoid repeated Python enumeration.
        key=np.zeros(s.shape[1],dtype=np.int64)
        for r in np.sort(s[:6 if pure else 4],axis=0):
            key=16*key+r
        if not pure:
            for r in np.sort(s[4:],axis=0):key=16*key+r
        u,a=np.unique(key,return_inverse=True)
        j=np.array([index[canonical(tuple((int(z)>>(4*h))&15 for h in reversed(range(6))),pure)] for z in u])
        np.add.at(v,j[a.ravel()],c)
    return list(map(int,v))

def check_sos(records):
    blocks,index=grouping(True)
    target=moment_polynomial(True,index)
    d=[0]*len(index);g=d.copy();rad=d.copy()
    check(len(records)==len(blocks)==15,"scalar records")
    for factor,(mu,V,A) in zip(records,blocks):
        U=np.array(factor,dtype=object)
        check(U.shape[0]==len(V) and all(type(i)==int for i in U.flat),"integer factor")
        Q=U@U.T
        w=[6*prod(int(G[i]) for i in z)//prod(factorial(h) for h in Counter(z).values()) for z in V]
        for (i,j),k in A.items():
            p=index[k]
            f=1 if i==j else 2
            g[p]+=f*int(Q[i,j])
            d[p]+=f*mu*w[i]*w[j]
            if i==j:rad[p]+=mu*w[i]
    error=sum((F(t,10**12)-F(b,2**80)-F(z,8000))**2/a
                for t,b,z,a in zip(target,g,rad,d))
    check(64*error<F(1,1000)**2,"SOS approximation too coarse")
    print("PASS restricted form is SOS, 15 scalar blocks, maximum order",max(len(v) for _,v,_ in blocks))

def check_hessian(z):
    blocks,index=grouping(False)
    check(len(index)==len(z) and all(type(i)==int for i in z),"moment count")
    target=moment_polynomial(False,index)
    value=sum(a*b for a,b in zip(z,target))
    check(value<0,"separation")
    for _,words,A in blocks:
        n=len(words)
        pd([[z[index[A[max(i,j),min(i,j)]]] for j in range(n)] for i in range(n)])
    print("PASS restricted directional Hessian is not SOS, blocks",len(blocks),
          "maximum order",max(len(v) for _,v,_ in blocks),"pairing on D^2F/2",value)

if __name__=="__main__":
    record=json.loads(Path(__file__).with_name('scalar.json').read_text())
    check_sos(record['factors'])
    check_hessian(record['Z'])
