# Exact separation of a 140-variable tensor sextic

## Definition

Write \(V=\mathbb R^4\otimes\mathbb R^5\otimes\mathbb R^7\). Use the Frobenius inner product. A point \(X\) of \(V\) has 140 real coordinates \(x_{ijk}\).

List all perfect matchings of slots \(0,\ldots,5\) in lexicographic order, starting at zero. In each matching the endpoints of an edge and the list of edges are sorted. For a triple \(u\) of matching indices, let \(D_u\) be the six-tensor on \(V\) whose entries are the products of Kronecker deltas along these edges, one matching in each of the three index modes. Write \(P_u(X)=\langle D_u,X^{\otimes6}\rangle\). Thus \(P_u\) is computed by identifying the indices on each edge and summing over free indices.

Let \(r_0,\ldots,r_{15}\) be the lexicographically smallest representatives of the orbits of triples under simultaneous relabeling of the six slots, in increasing order. They are
\[
\begin{array}{rrrr}
(0,0,0)&(0,0,1)&(0,0,4)&(0,1,0)\\
(0,1,1)&(0,1,2)&(0,1,3)&(0,1,4)\\
(0,1,5)&(0,4,0)&(0,4,1)&(0,4,2)\\
(0,4,4)&(0,4,5)&(0,4,8)&(0,4,13).
\end{array}
\]
For an integer vector \(c\), the sextic under test is \(F_c=\sum_i c_i P_{r_i}\). The first basis element is \(P_{r_0}=\|X\|^6\). The standalone script `non.py` tests
\[
\begin{aligned}
 c=(&153169410,-83669324,37595101,-355993044,\\
   &-213084057,295464475,288811682,-242427599,\\
   &24275836,225169133,707870378,-1000000000,\\
   &58905605,-56446512,485784023,-300040579).
\end{aligned}
\]
The final separating value is
\[
L(F_c)=-\frac{663420266858617421}{71000710000000}.
\]

## Construction of a linear functional

For each \(u\), write \([u]\) for the index of its representative. Define
\[
 A_{ij}=\sum_{[u]=j}\langle D_{r_i},D_u\rangle .
\]
Each inner product equals \(\prod_{h=1}^3 d_h^{\ell_h}\), where \((d_1,d_2,d_3)=(4,5,7)\) and \(\ell_h\) counts the connected components of the union of the two matchings in mode \(h\). Indeed every such component has one common index. The script builds \(A\) from these counts and selects rational target values \(y_i\) by perturbing its recorded vector toward the spherical moment vector \(A_{\cdot,0}/A_{00}\). Only the precise rational values matter.

Solve \(A m=y\) by rational elimination. The symmetric tensor
\[
 T=\sum_u m_{[u]}D_u
\]
defines a linear functional \(L\) on all sextics by \(L(\langle S,X^{\otimes6}\rangle)=\langle T,S\rangle\). This is independent of the choice of \(S\) since the polynomial determines its symmetrization and \(T\) is invariant under all slot permutations. It follows that \(L(P_{r_i})=y_i\) and \(L(F_c)=c^\top y\).

## Why eight small matrices suffice

Flatten \(T\) into a linear map on \(V^{\otimes3}\), placing slots \(0,1,2\) in the row and slots \(3,4,5\) in the column. Its quadratic form on any cubic coefficient tensor equals \(L\) applied to the corresponding cubic square. It therefore suffices to prove that the flattening is positive semidefinite.

In one mode of dimension \(d\), a matching acts on \((\mathbb R^d)^{\otimes3}\). For \(i=0,1,2\), let \(B_i(v)\) insert the vector \(v\) in slot \(i\) and the identity two-tensor in the other two slots. Then \(B_i^\top B_j=G_{ij}I\) with \(G_{ij}=d\) on the diagonal and 1 off it. The trace space is the sum of the images of the \(B_i\). The matrix \(G\) is positive definite. Write \(H\) for its orthogonal complement. Both spaces are invariant under all local matching maps, as follows from the two possible edge patterns.

* Three crossing edges give a tensor-slot permutation \(U\). If \(p\) carries column slot \(j\) to row slot \(p(j)\), then \(B_a^\top U B_b=G_{a,p(b)}I\).
* A single crossing edge from column slot \(j\) to row slot \(i\) gives \(B_i B_j^\top\). Its entries between trace vectors are \(G_{ai}G_{jb} I\). Its restriction to \(H\) is zero.

For each choice of a trace space or \(H\) in each of the three modes, discard the identity factors from the trace spaces. On each \(H\), replace the permutation representation by the regular representation of the six-element group \(S_3\). Positivity in this larger test implies positivity on \(H\). Indeed any orthogonal representation \(\rho\) embeds isometrically into a sum of copies of the left regular representation by
\[
 v\longmapsto 6^{-1/2}\sum_{g\in S_3} e_g\otimes \rho(g^{-1})v.
\]
The dimensions of these eight tests before reduction are products of factors 3 for trace and 6 for regular.

The full tensor \(T\) is invariant under the independent permutations of its three row and three column slots. In the reduced local tests these permutations simultaneously permute the trace labels and the entries of each regular basis word. Consequently entries depend only on the row orbit and the column orbit separately. Keeping one row and column per orbit is sufficient, since the unreduced matrix is obtained by duplicating rows and matching columns. The reduced orders are \(36,18,18,9,18,9,9,5\). The script multiplies by a common positive denominator and checks positive definiteness of these eight matrices by fraction-free symmetric elimination. Every pivot must be strictly positive.

It follows that \(L\) is nonnegative on every cubic square. The final exact test \(L(F_c)<0\) proves that \(F_c\) is not SOS. A general polynomial SOS expression for a homogeneous sextic would necessarily use homogeneous cubics, since highest and lowest degree parts of nonzero real square sums cannot cancel.

This argument only certifies non-SOS. Global convexity requires separate verification.

