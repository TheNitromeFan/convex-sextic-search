"""Numerical Hessian search for the 140-variable tensor candidate.

Requires NumPy, SciPy, Python 3.10+ and non.py. A nonnegative sampled minimum
cannot certify convexity. With --save write the best point and direction.
"""
import argparse
from itertools import combinations
import numpy as np
from scipy.optimize import minimize
from non import M, DIMS, COEFFICIENTS, orbits

# Divide by a positive scale to keep the values near 1.
C = np.array(COEFFICIENTS, dtype=float)/1_000_000_000
GRAM_ORDER = [0, 4, 3, 1, 5, 12, 10, 7, 13, 9, 6, 11, 2, 8, 14]


def transpose(A):
    return np.swapaxes(A, -1, -2)


def gradient(X, coefficients=C):
    """Euclidean gradients for a batch of sextic inputs.

    The first 15 contractions are inner products of five cubic maps. Their
    Jacobians are self-adjoint. The last contraction is tr(G^3) for the
    partial transpose G of the pair Gram matrix in the first two modes.
    """
    n,a,b,c = X.shape
    x = X.reshape(n, -1)
    r = (x*x).sum(1, keepdims=True)
    maps = [r*x]
    shapes = []
    for m in range(1, 4):
        y = X.swapaxes(1,m)
        u = y.reshape(n, y.shape[1], -1)
        shapes.append((u,y.shape))
        maps.append((u@transpose(u)@u).reshape(y.shape).swapaxes(1,m).reshape(n,-1))

    def partial(z):
        return z.reshape(n,a,b,a,b).transpose(0,1,4,3,2).reshape(n,a*b,a*b)

    v = X.reshape(n,a*b,c)
    G = partial(v@transpose(v))
    maps.append((G@v).reshape(n,-1))
    Q = np.zeros((5,5))
    Q[np.triu_indices(5)] = coefficients[GRAM_ORDER]
    z = (Q+Q.T)@np.stack(maps,axis=1)
    out = r*z[:,0] + 2*x*(x*z[:,0]).sum(1,keepdims=True)
    for m,(u,shape) in enumerate(shapes,1):
        w = z[:,m].reshape(X.shape).swapaxes(1,m).reshape(u.shape)
        delta = (w@transpose(u)+u@transpose(w))@u + u@transpose(u)@w
        out += delta.reshape(shape).swapaxes(1,m).reshape(n,-1)
    w = z[:,4].reshape(v.shape)
    out += (partial(w@transpose(v)+v@transpose(w))@v + G@w
            + 6*coefficients[15]*partial(G@G)@v).reshape(n,-1)
    return out


def objective(point, shape, coefficients=C):
    """Return h=D²(F/10^9)[y,y]/6 on unit spheres and its gradient."""
    z = point.reshape(2,-1)
    lengths = np.linalg.norm(z,axis=1)
    x,y = unit = z/lengths[:,None]
    # The six gradients determine the coefficients of grad F(x+t y),
    # a polynomial of degree five. Extract the t^2 and t coefficients.
    batch = np.array([x,x+y,x-y,x+y/2,x-y/2,y]).reshape(6,*shape)
    a,b,c,d,e,f = gradient(batch,coefficients)
    dx = (16*(d+e-2*a)-(b+c-2*a))/18
    dy = (8*(d-e)-(b-c)+1.5*f)/18
    value = x@dx/4
    g = np.array([dx,dy])
    g -= unit*(g*unit).sum(1,keepdims=True)
    return value,(g/lengths[:,None]).ravel()


def direct(x,y,coefficients=C):
    """Compute the same h directly from the 16 matching definitions."""
    vals = []
    for rep in orbits()[0]:
        slots = [[0,0,0] for _ in range(6)]
        for mode,i in enumerate(rep):
            for t,(u,v) in enumerate(M[i]):
                slots[u][mode] = slots[v][mode] = 3*mode+t
        total = 0.
        for pair in combinations(range(6),2):
            args = []
            for j in range(6):
                args.extend([y if j in pair else x,slots[j]])
            total += np.einsum(*args,[],optimize='greedy')
        vals.append(total/3)
    return np.array(vals)@coefficients


def check():
    rng = np.random.default_rng(41)
    shape = (2,3,4)
    z = rng.normal(size=(2,*shape))
    z /= np.linalg.norm(z.reshape(2,-1),axis=1)[:,None,None,None]
    reference = direct(*z,np.eye(16))
    q = np.array([objective(z,shape,c)[0] for c in np.eye(16)])
    if np.max(abs(q-reference)) > 1.e-12:
        raise ArithmeticError('Contractions disagree')
    direction = rng.normal(size=z.size)
    t = 1.e-5
    f = lambda a: objective(z.ravel()+a*direction,shape)[0]
    est = (f(t)-f(-t))/(2*t)
    if abs(est-objective(z,shape)[1]@direction)>1.e-7:
        raise ArithmeticError('Gradient check failed')
    print('PASS  All 16 contractions agree on the test pair. Gradient check passed.')


def search(restarts,seed,save):
    rng = np.random.default_rng(seed)
    overall = float("inf")
    for shape in [DIMS,(4,5,5),(4,4,4),(3,3,3),(2,3,4),(2,2,2)]:
        best = float("inf")
        for _ in range(restarts):
            z = rng.normal(size=2*np.prod(shape))
            res = minimize(objective,z,args=(shape,),jac=True,method='L-BFGS-B',
                           options={'maxiter':300,'ftol':1.e-13,'gtol':1.e-9})
            if res.fun < best:
                best = res.fun
                pair = res.x.reshape(2,-1)
                pair /= np.linalg.norm(pair,axis=1,keepdims=True)
        pair = pair.reshape(2,*shape)
        ref = direct(*pair)
        if abs(best-ref)>1.e-11:
            raise ArithmeticError('Direct evaluation failed')
        print(f'{shape}  best value {best:.12g}',flush=True)
        if best<overall:
            overall = best
            if save:
                pad = np.zeros((2,*DIMS))
                pad[:,:shape[0],:shape[1],:shape[2]]=pair
                np.savez(save,x=pad[0],y=pad[1],h=best)
    print('Lowest observed D^2F(x)[y,y] / (6 * 10^9) =',overall)
    print('This is a numerical search only. Global convexity remains unproved.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--restarts',type=int,default=12)
    parser.add_argument('--seed',type=int,default=200)
    parser.add_argument('--save',default=None)
    args = parser.parse_args()
    if args.restarts<1:
        parser.error('--restarts must be positive')
    check()
    search(args.restarts,args.seed,args.save)

