# Linear sections of the six-dimensional sign cube

Let $C=\{-1,1\}^6$. For a nonzero real vector $\theta$ define
$$
 S(\theta)=\{\sigma\in C:\theta\cdot\sigma=0\}.
$$
The rank of a section is the dimension of the real span of its sign vectors. Identify sections under permutations of the six positions and independent sign changes in those positions. Two opposite sign vectors form one pair. The rank of the empty set is zero.

There are **seven maximal types**, all of rank five, and **18 additional types**, including the empty section. Every nonmaximal section is the intersection of two maximal sections. All but one of the 18 can be obtained using two distinct maximal types.

## Maximal sections

The six digits of a normal list its nonnegative entries in increasing order. The last column counts all distinct images of its section before taking the quotient by symmetries.

| Type | Primitive normal | Pairs | Images |
|---|---|---:|---:|
| A | 000011 | 16 | 30 |
| B | 001111 | 12 | 120 |
| C | 011112 | 8 | 480 |
| D | 111111 | 10 | 32 |
| E | 111113 | 5 | 192 |
| F | 111122 | 7 | 480 |
| G | 111223 | 5 | 1920 |

For completeness take five independent rows in a rank-five section. Their alternating $5\times5$ minors give a nonzero normal. Every such determinant is divisible by $2^4$, by subtracting one row from the other four. Each has magnitude at most $5^{5/2}<56$ by Hadamard's inequality. Dividing by 16 thus gives integer entries of magnitude at most three. Remove their common divisor, change signs and permute to sort. The verifier tries every such normal and retains precisely the seven with section rank five. In rank five the normal is unique up to scaling. Its sorted absolute primitive entries therefore distinguish the types.

Every lower-rank section is properly contained in one of these maximal sections. In fact, take independent vertices spanning the section and extend them to a basis of six vertices of $C$. This is possible because $C$ spans the whole space. Omit one added vertex at a time and span the five remaining vertices. These hyperplanes intersect in the span of the original section. Their intersections with $C$ are maximal sections.

## Nonmaximal sections and their incidences

In each row the seven incidence counts are the numbers of maximal sections of the stated type containing **one fixed image** of the row. An entry of 2 means two distinct hyperplanes of that type. Each displayed normal defines the section by one equation. Other inequivalent normals can define that same lower-rank section.

| ID | Rank | Normal | Pairs | Images | A | B | C | D | E | F | G |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 4 | 000112 | 8 | 80 | 3 | 0 | 0 | 0 | 0 | 0 | 0 |
| 9 | 4 | 001122 | 8 | 180 | 2 | 2 | 0 | 0 | 0 | 0 | 0 |
| 10 | 4 | 011222 | 6 | 960 | 1 | 2 | 2 | 0 | 0 | 0 | 0 |
| 11 | 4 | 112222 | 6 | 240 | 1 | 1 | 0 | 2 | 0 | 2 | 0 |
| 12 | 4 | 112233 | 5 | 480 | 0 | 3 | 0 | 0 | 0 | 3 | 0 |
| 13 | 4 | 111234 | 4 | 1920 | 1 | 0 | 2 | 0 | 0 | 2 | 2 |
| 14 | 4 | 112334 | 4 | 1440 | 0 | 2 | 2 | 0 | 0 | 0 | 4 |
| 15 | 4 | 122223 | 4 | 480 | 1 | 0 | 2 | 1 | 2 | 0 | 0 |
| 16 | 3 | 001113 | 4 | 120 | 6 | 3 | 0 | 0 | 0 | 0 | 0 |
| 17 | 3 | 011233 | 4 | 480 | 4 | 6 | 6 | 0 | 0 | 0 | 0 |
| 18 | 3 | 112244 | 4 | 120 | 3 | 6 | 0 | 4 | 0 | 12 | 0 |
| 19 | 3 | 111333 | 3 | 640 | 3 | 3 | 6 | 3 | 3 | 6 | 3 |
| 20 | 3 | 122344 | 3 | 1440 | 2 | 6 | 8 | 0 | 0 | 5 | 12 |
| 21 | 2 | 022233 | 2 | 96 | 10 | 15 | 20 | 0 | 0 | 0 | 0 |
| 22 | 2 | 111344 | 2 | 240 | 7 | 15 | 24 | 6 | 8 | 30 | 32 |
| 23 | 2 | 112336 | 2 | 160 | 6 | 18 | 36 | 0 | 0 | 18 | 72 |
| 24 | 1 | 133344 | 1 | 32 | 15 | 45 | 120 | 10 | 30 | 105 | 300 |
| 25 | 0 | 000001 | 0 | 1 | 30 | 120 | 480 | 32 | 192 | 480 | 1920 |

For rank four, any two different containing hyperplanes have intersection exactly the real span of the section. For smaller ranks, their four-dimensional intersection can contain cube vertices of smaller rank. The [incidence data](cube_sections.json) list precisely the pairs of types realizing each section and the count per fixed image. The only row requiring two hyperplanes of the same type is ID 8.

### Consequences for supports of the 64-variable form

Index the coordinates of a sign vector by bits starting from the least significant bit. Label $j$ corresponds to $\sigma_i=(-1)^{\operatorname{bit}_i(j)}$, and $63-j$ to $-\sigma$. A base vector's support is a union of such pairs. Its rank is the dimension of the span of its active sign vectors. For rank below six, close the support by taking all cube vertices in that span. This is one of the sections above. Indeed, a generic nonzero normal perpendicular to the span avoids the finitely many additional perpendicularity conditions from outside vertices.

* At rank at most three, choosing independent supported rows determines each bit column on the entire support. Up to complement there are at most four distinct columns. The two-tie theorem therefore applies.
* At rank four, six of the eight types lie in a type A hyperplane, which ties two positions up to complement. The two exceptions are ID 12 and ID 14. Both lie in type B. Thus tests on types A and B with unrestricted directions suffice to cover all ranks below five.
* The representative of ID 12 has labels $15,21,22,25,26$ and their complements. It is the intersection of the sections with normals $001111$ and $111122$. The representative of ID 14 has labels $15,23,25,26$ and their complements. It is the intersection for $001111$ and $111223$.

The classification alone does not determine the Hessian's sign.

## Exact enumeration

Run `python -B -O cube_sections.py` with the standard library. The script stores a section as a 32-bit mask of labels $0,\ldots,31$, one per antipodal pair. It generates all signed and permuted images of the seven maximal sections. Starting from the entire cube, it intersects one representative of each discovered orbit with each of those 3254 images. This suffices since transporting a section to its representative also transports any cutting hyperplane to another image in the list. The orbit calculation uses adjacent transpositions and a sign change in the first position, which generate every signed permutation.

The basis extension argument shows that this procedure reaches every proper section. Conversely every intersection obtained is the set of all cube vertices lying in a proper span, so a single normal exists by the generic-normal argument. To display one, the script enumerates primitive sorted normals in increasing order of largest entry, then lexicographic order. For each section it records the first normal encountered. All ranks use integer row elimination.

The exact counts by rank, in order from five down to zero, are $3254,5780,2800,496,32,1$. The script checks the incidence file when present. Use `--write` to regenerate it. The optional `--independent` check also enumerates independent vertex subsets containing label zero and compares their span closures with the orbit list. It suffices to fix that label because sign changes act transitively on cube vertices.
