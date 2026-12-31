"""Integer upper certificate on quartic concentration of any nonpositive eigendirection."""
from product_verify import (sex, oct, check, norm, count, basis, C, multisets, product,
                            np, gzip, json, Path, Fraction, Counter)

def target(classes,label,k,a,b):
    columns,index = sex()
    lift = np.array([[label[(v[0],v[1],v[2],v[4],v[3],i,1-i,v[5])]
                     for i in (0,1)] for v in columns])
    mix = np.array([[label[(v[0],v[1],v[2],i,v[3],v[4],1-i,v[5])]
                     for i in (0,1)] for v in columns])
    bits = np.array(list(product(range(2),repeat=6)))
    H = [0]*4237
    for s in multisets(range(10),6):
        for mat,coeff in ((lift,a),(mix,b)):
            inds = classes(mat[np.array(s),bits])
            for u,d in Counter(map(int,inds)).items():
                H[u] += d*count(s)*C[index[s]]*coeff
    R = [0]*4237
    for w,h in [((0,1,2,3),k),((0,1,2,3),-10**6)]:
        D = {label[norm(t+tuple(1-t[i] for i in w))] for t in product(range(2),repeat=4)}
        if h<0:
            D = {label[(0,0,a,b,1,1,1-a,1-b)] for a,b in product(range(2),repeat=2)}
            h*=2
        check(len(D)==(8 if h>0 else 4))
        for s in multisets(sorted(D),6):
            R[classes(np.array(s))] += h*count(s)
    check(sum(R)==64**4*k-2*64**3*10**6)
    return [Fraction(c,2*10**25)+Fraction(r,16*10**6) for c,r in zip(H,R)]

def gram(L,p,q):
    m = 1<<24
    check(len(L[0])<=715 and all(type(v)==int and abs(v)<(1<<50) for v in L.flat))
    a,b = np.divmod(L.astype(np.int64),m)
    v = a@b.T
    return ((a@a.T)[p,q].astype(object)*(m*m)
            +(v+v.T)[p,q].astype(object)*m+(b@b.T)[p,q].astype(object))

def verify():
    with gzip.open(Path(__file__).with_name("mass.json.gz"),"rt") as f:
        k,a,b,matrices = json.load(f)
    check(all(type(v)==int for v in [k,a,b]) and k==900000 and len(matrices)==84)
    check((a,b)==(541780765802437,-73929451390271))
    check(a>0 and a+b>0)
    print("Parameters",k,a,b,flush=True)
    classes,label = oct(6)
    H = target(classes,label,k,a,b)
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
    print("PASS quartic concentration upper bound",Fraction(k+1,10**6))

if __name__=="__main__":
    verify()

