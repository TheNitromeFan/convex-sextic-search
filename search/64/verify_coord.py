"""Check positivity on a cap by exact class coefficient residuals."""
from pathlib import Path
from cap import *

def verify(threshold):
    R,N,index=classes()
    with np.load(Path(__file__).with_name('coord%d.npz'%threshold)) as z:
        def gram(i,n,p,q):
            A=z['L%d'%i]
            check(A.dtype==np.int64 and A.ndim==2 and len(A)==n)
            T=A.astype(object)
            return (T@T.T)[p,q]*np.where(p==q,1,2)
        rad=np.zeros_like(N)
        count0=np.zeros_like(N)
        E=np.zeros(len(N),dtype=object)
        i=0
        for h,k,m,p,q,I in mainblocks(index):
            np.add.at(count0,I,k*m[p]*m[q]*np.where(p==q,1,2))
            np.add.at(rad,I[p==q],k*m[p[p==q]])
            np.add.at(E,I,2000*gram(i,len(m),p,q))
            i+=1
        check(np.array_equal(count0,N) and rad.sum()==64**3)
        for h,k,n,p,q,J in smallblocks(index):
            B=gram(i,n,p,q)
            np.add.at(E,J[:,0],2000*B)
            for j in range(64):np.add.at(E,J[:,j],-threshold*B)
            i+=1
        print('blocks',i,'classes',len(N))
        check(i==60 and len(N)==2456)
        u=math.lcm(10**12,8*20000,2000*2**64)
        d=math.lcm(*set(map(int,N)))
        r=R.astype(object)*N*(u//10**12)-rad.astype(object)*(u//160000)-E*(u//(2000*2**64))
        e=sum(int(v)**2*(d//int(n)) for v,n in zip(r,N))
        print('Residual upper bound (approx.)',8*(e/(u*u*d))**.5)
        check(64*e*10**12 < u*u*d)
        print('PASS threshold',threshold,'/1000, curvature >= 49/1000000')
if __name__=='__main__':verify(780)
