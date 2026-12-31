"""Upper bound on scalar value at every base point with a nonpositive Hessian eigenvalue."""
from product_verify import (sex, oct, check, norm, count, basis, C, multisets, product,
                            np, gzip, json, Path, Fraction, Counter)
from math import comb

def weights(q,mode):
    """Check the tensor-square eigenvalues and sum coefficients on slot orbits."""
    check(len(q)==28 and all(type(b)==int for b in q))
    Q={(a,b,6-a-b):q[k] for k,(a,b) in enumerate((a,b) for a in range(7) for b in range(7-a))}
    least=None
    greatest=0
    for u in range(7):
        for r in range(u+1):
            mu=sum((-1)**i*comb(r,i)*comb(u-r,c-i)*Q[u-c,6-u,c]
                   for c in range(u+1) for i in range(min(r,c)+1))
            greatest=max(greatest,mu)
            least=mu if least is None else min(least,mu)
    print("Mode",mode,"least numerator",least,"greatest numerator",greatest,flush=True)
    check(least>=0 and 0<greatest<=(20*10**16)//32)
    P=Counter()
    for (a,b,c),q0 in Q.items():
        j=(max(a,b),min(a,b),c) if mode==2 else tuple(sorted((a,b,c),reverse=True))
        P[j]+=comb(6,a)*comb(6-a,b)*q0
    for (a,b,c),v in P.items():
        yield np.array([0]*a+[1]*b+[2]*c),v

def target(classes,label,k,quad):
    cols,index=sex()
    # An ordered list of six normalized columns determines the original coefficient.
    L=np.full(10**6,-1,dtype=np.int32)
    powers=10**np.arange(6)
    for s,i in index.items():
        L[np.array(s)@powers]=i
    check(len(C)==27 and max(map(abs,C))<10**10)
    H=[0]*4237
    check(quad[1]==[0]*28)
    for mode,q in zip([2],quad[:1]):
        y=mode==2
        def extend(v,i):
            a,b,c=[v[5]^int(t==i) for t in range(3)]
            row=(v[0],v[1],v[2],v[4],v[3],a,b,c) if y else (v[0],v[1],v[2],v[3],a,b,c,v[4])
            return label[row]
        def table(col):
            return np.array([[extend(v,i) for i in range(3)] for v in col])
        tab=table(cols)
        items=list(weights(q,mode))
        val=np.zeros((len(items),4237),dtype=np.int64)
        for start in range(0,10**6,50000):
            s=np.arange(start,start+50000)[:,None]//powers%10
            i=L[np.sort(s,axis=1)@powers]
            check(i.min()>=0)
            z=np.array(C,dtype=np.int64)[i]*64
            for j,(a,v) in enumerate(items):
                np.add.at(val[j],classes(tab[s,a]),z)
        for (a,v),h in zip(items,val):
            for i,u in enumerate(h):
                H[i]+=v*int(u)
    bits=np.array(list(product(range(2),repeat=6)))
    lift=np.array([[label[(u[0],u[1],u[2],b,u[3],u[4],u[5],1-b)] for b in (0,1)] for u in cols])
    F=[0]*4237
    for u,i in index.items():
        I=classes(lift[np.array(u),bits])
        for j,d in Counter(map(int,I)).items():
            F[j]+=d*C[i]*count(u)
    R=[0]*4237
    E={label[norm(t+tuple(1-x for x in t))] for t in product(range(2),repeat=4)}
    check(len(E)==8)
    for s in multisets(sorted(E),6):
        R[classes(np.array(s))]+=count(s)
    check(sum(R)==64**4)
    return [Fraction(32*u,2*10**28)-Fraction(a,2*10**12)+Fraction(k*v,16*10**6) for u,a,v in zip(H,F,R)]


def gram(L,p,q):
    m = 1<<24
    check(len(L[0])<=715 and all(type(v)==int and abs(v)<(1<<50) for v in L.flat))
    a,b = np.divmod(L.astype(np.int64),m)
    v = a@b.T
    return ((a@a.T)[p,q].astype(object)*(m*m)
            +(v+v.T)[p,q].astype(object)*m+(b@b.T)[p,q].astype(object))

def lower():
    # The residual from POSITIVE.md and the coefficients from TILT.md.
    L = Fraction(19143088889,10**12) - Fraction(
        1566449169705715320021813384258253,
        1208925819614629174706176000000000000)
    U = Fraction(889863609913,6400000000000)
    A = Fraction(1,20)
    t = Fraction(38,1000)
    check((1+t)**3*L - 15*A*t**2 - U*t**3 > Fraction(18869,10**6))
    check(12*L*t*(1+t) - 15*(U-A)*t**2 > Fraction(6519,10**6))
    print("PASS lower-bound constants, assuming POSITIVE and TILT")

def verify():
    lower()
    with gzip.open(Path(__file__).with_name("dense.json.gz"),"rt") as f:
        k,quad,matrices = json.load(f)
    check(type(k)==int and k==120000 and len(quad)==2 and len(matrices)==84)

    print("Scalar threshold in millionths",k,flush=True)
    classes,label = oct(6)
    H = target(classes,label,k,quad)
    table = np.full((16,16),-1,int)
    for v in product(range(2),repeat=4):
        for w in product(range(2),repeat=4):
            if sum(v)+sum(w)==4:
                table[int(''.join(map(str,v)),2),int(''.join(map(str,w)),2)] = label[norm(v+w)]
    F = np.zeros(4237,dtype=object)
    for u,t in enumerate(multisets(range(4),6)):
        W = basis(t)@np.array([8,4,2,1])
        n = len(W)
        p,q = np.tril_indices(n)
        L = np.array(matrices[u],dtype=object)
        check(L.ndim==2 and L.shape[0]==n)
        G = gram(L,p,q)*np.where(p==q,1,2).astype(object)
        for e in product(*[(0,1) if j<2 else (0,) for j in t]):
            V = table[W[p],np.where(e,W[q],15-W[q])]
            check(V.min()>=0)
            I = classes(V)
            sign = (-1)**sum(a for a,j in zip(e,t) if j==1)
            np.add.at(F,I,G if sign==1 else -G)
    err = sum(abs(a-Fraction(int(b),2**88)) for a,b in zip(H,F))
    print("Target",k,"millionths, residual",float(err))
    check(err<Fraction(1,10**6))
    print("PASS scalar upper bound",Fraction(k+1,10**6))

if __name__=="__main__":
    verify()






