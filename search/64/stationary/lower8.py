"""Verify a global lower bound for the normalized Hessian on unit spheres."""
from product_verify import (sex, oct, check, norm, count, basis, C, multisets, product,
                            np, gzip, json, Path, Fraction, Counter)

def target(classes,label,k):
    columns,index = sex()
    lift = np.array([[label[(v[0],v[1],v[2],v[4],v[3],a,1-a,v[5])]
                     for a in (0,1)] for v in columns])
    bits = np.array(list(product(range(2),repeat=6)))
    H = [0]*4237
    for s in multisets(range(10),6):
        inds = classes(lift[np.array(s),bits])
        for u,d in Counter(map(int,inds)).items():
            H[u] += d*count(s)*C[index[s]]
    D = {label[norm(t+tuple(1-i for i in t))] for t in product(range(2),repeat=4)}
    R = [0]*4237
    for s in multisets(sorted(D),6):
        R[classes(np.array(s))] += count(s)
    check(sum(R)==64**4)
    return [Fraction(c,2*10**12)+Fraction(k*r,16*10**6) for c,r in zip(H,R)]

def gram(L,p,q):
    # Each Gram entry is a sum of at most 715 products.
    # Splitting into two limbs keeps all partial sums below 2^60.
    m = 1<<24
    check(len(L[0])<=715 and all(type(v)==int and abs(v)<m*m for v in L.flat))
    a,b = np.divmod(L.astype(np.int64),m)
    v = a@b.T
    return ((a@a.T)[p,q].astype(object)*(m*m)
            +(v+v.T)[p,q].astype(object)*m+(b@b.T)[p,q].astype(object))

def verify():
    with gzip.open(Path(__file__).with_name("low8.json.gz"),"rt") as f:
        k,matrices = json.load(f)
    check(type(k)==int and 0<k<=5000 and len(matrices)==84)
    classes,label = oct(6)
    H = target(classes,label,k)
    table = np.full((16,16),-1,int)
    for a in product(range(2),repeat=4):
        for b in product(range(2),repeat=4):
            if sum(a)+sum(b)==4:
                table[int(''.join(map(str,a)),2),int(''.join(map(str,b)),2)] = label[norm(a+b)]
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
    print("Target shift",k,"millionths, residual",float(err))
    check(err<Fraction(1,10**6))
    print("PASS lower bound",Fraction(-k-1,10**6))

if __name__=="__main__":
    verify()
