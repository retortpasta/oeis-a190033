# A sharp recurrence for commuting binary blocks at every width

Yusuke Saito · 10 December 2026 · AI-assisted with OpenAI Codex · Unrefereed research note

[OEIS A190033](https://oeis.org/A190033) · [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification program](verify.py) · [Collection](https://github.com/retortpasta/integer-sequence-proofs)

**日本語要約**　全幅で最小7次。最後に漸化式が外れるのは $k=1$ で $n=11$ 、$k\ge2$ で $n=k+8$ 。配列の実寸は $(n+2)\times(k+2)$ 。

Let $T(n,k)$ count binary $(n+2)\times(k+2)$ arrays in which each pair of horizontally or vertically adjacent three-by-three windows commutes under ordinary matrix multiplication. Adjacent windows are shifted by one cell. Both indices start at one.

R. H. Hardin's [OEIS A190033](https://oeis.org/A190033) (4 May 2011) records an empirical recurrence with explicit thresholds for $k=1,\ldots,8$. We establish the recurrence for every width, including its exact threshold and minimal order.

## Theorem

Let $a_n=T(n,k)$ for any $k\ge1$. Put $m=11$ for $k=1$ and $m=k+8$ for $k\ge2$. For every $n>m$,

$$
a_n=2a_{n-1}-a_{n-2}+a_{n-3}-2a_{n-4}+a_{n-5}+a_{n-6}-a_{n-7}.
$$

In every column this fails at $n=m$. The table below gives the independent strip calculation for the first eight columns. No homogeneous constant-coefficient recurrence of smaller order holds eventually over the rationals.

| $k$ | Number of states $d$ | Edges | $m$ | Residual at $m$ |
|---:|---:|---:|---:|---:|
| 1 | 512 | 112 | 11 | 19 |
| 2 | 112 | 45 | 10 | 25 |
| 3 | 228 | 79 | 11 | 25 |
| 4 | 415 | 155 | 12 | 81 |
| 5 | 616 | 235 | 13 | 169 |
| 6 | 880 | 295 | 14 | 225 |
| 7 | 1,205 | 355 | 15 | 289 |
| 8 | 1,508 | 423 | 16 | 361 |

## A strip certificate for the first eight columns

A state is a valid strip of height three and width $k+2$. Every valid strip of height four gives an edge from its top three rows to its bottom three rows. Consecutive edges glue uniquely because the three common rows agree. Every horizontal pair of windows is contained in a state and every vertical pair in an edge. Hence valid arrays of height $n+2$ correspond bijectively to walks of length $n-1$ on this graph. With $M$ its adjacency matrix and $e$ the all-ones vector,

$$
a_n=e^{\mathsf T}M^{n-1}e.
$$

For reproducibility, enumerate all height-three and height-four strips of width three, discarding the height-four ones that violate vertical commutation. To extend a valid strip by one column, test each possible binary column. Check horizontal commutation in its last four columns at every available row and, for height four, vertical commutation in the last three columns. These are precisely the newly introduced constraints. The horizontal test in the script works with transposed windows, which preserves commutation.

Put $Q(x)=1-2x+x^2-x^3+2x^4-x^5-x^6+x^7$ and let $q_j$ denote its coefficients. For $n\ge8$ the recurrence residual is

$$
b_n=\sum_{j=0}^7q_ja_{n-j}
=e^{\mathsf T}M^{n-8}\left(\sum_{j=0}^7q_jM^{7-j}\right)e.
$$

By Cayley–Hamilton, the sequence $b_n$ satisfies a monic recurrence of order $d$ from this representation. It therefore suffices to check that the $d$ residuals from $m+1$ through $m+d$ vanish. Running `python3 -I -B verify.py` (Python 3.9 or later) performs these exact integer checks and verifies the nonzero residuals in the table. The finite length follows from the number of states and is independent of the number of terms listed online.

Finally $P(x)=Q(x)\sum_{n\ge1}a_nx^n$ is now proved to be a polynomial of degree $m$. The script prints its coefficients in increasing order, omitting the zero constant term, and computes $\gcd(P,Q)$ modulo 101. In each case the gcd has degree zero. Since $Q$ is monic, a nonconstant common factor over the rationals could be taken monic integral by Gauss's lemma and would remain nonconstant modulo 101. Thus $Q$ is the reduced denominator, proving minimality.

## All widths by diagonal transfer

Here is a second, uniform argument. It covers every $k\ge4$ and supplies the exact last failure $n=k+8$. The strip proof above takes care of the three small widths and gives independent checks for the next five.

**Encoding.** Use zero-based coordinates and set $l=n-k\ge1$. For these dimensions, validity is equivalent to validity of all four-by-four blocks. Indeed every required comparison lies in one such block. Of the 65,536 binary blocks, 45 are valid, as checked by the strip enumerator. Each has equal entries at $(1,1)$ and $(2,2)$. Hence the strictly interior cells along a northwest to southeast diagonal are constant.

Index a diagonal by row minus column. Record its first and last bits $F,B$ and the common interior bit $C$ when present. A diagonal of length one uses only $F$. The first cell lies on the top or left, the last on the bottom or right. No information is lost.

Group the four-by-four blocks by the diagonal $d$ of their top left corner. Each block sees diagonal offsets $-3$ through $3$. The following symbols describe which sides of the large rectangle it touches. T, L and R mean top, left and right, and I means no side. A combination without spaces denotes a single block meeting both named sides. The list in each row runs from northwest to southeast. If several interior blocks occur consecutively, one copy suffices because they read identical bits.

| Group $d$ | Block types | Transfer | Local assignments |
|---|---|---|---:|
| $2-k$ | TR | $A$ | 37 |
| $3-k$ | T R | $B_0$ | 93 |
| $4-k,\ldots,-1$ | T I R | $U$ | 174 |
| $0$ | TL I R | $E$ | 298 |
| $1,\ldots,l-1$ | L I R | $M$ | 122 |

To verify the list, the block origins range over an $(n-1)\times(k-1)$ rectangle. A negative diagonal has $k-1+d$ origins and a diagonal from 0 through $l$ has $k-1$. The remaining groups beginning with $l$ are the half-turn of those through zero. A half-turn preserves commutation because each window is conjugated by the reversal matrix. The repeated middle group is empty for $l=1$.

**Transitions.** For a group in the table, use one valid block per listed type. At a position $(i,j)$ in such a block use offset $i-j$ and assign the bit to $F$ on its top edge if type T is present or on the left edge if L is present. Otherwise use $B$ on the right edge if R is present, and $C$ everywhere else. The top-right corner of TR uses $F$. Reject conflicting assignments to any shared variable. Each compatible choice of blocks gives one assignment, since each block is recovered by reading these variables.

At a cut keep six consecutive $C$ bits, three $F$ bits and three $B$ bits, in that order. Relative to the current $d$, the index ranges are as follows.

| Bits | Incoming | Outgoing |
|---|---|---|
| $C$ | $-3,\ldots,2$ | $-2,\ldots,3$ |
| $F$ | $-3,\ldots,-1$ before or at group 0, otherwise $0,\ldots,2$ | $-2,\ldots,0$ before group 0, otherwise $1,\ldots,3$ |
| $B$ | $-3,\ldots,-1$ | $-2,\ldots,0$ |

The first group has no incoming state. Its outgoing $C$ at offset $-2$ is absent and uses a sentinel, just as in the incoming state of the next group. All other displayed slots exist. The ranges follow by intersecting successive dependencies. Before group zero the top edge reads $F$ at offsets $-3$ to 0, the left edge thereafter reads offsets 0 to 3, and group zero reads both. The right edge reads $B$ at offsets $-3$ through 0. The interior reads $C$ across all seven offsets once the diagonal has at least three origins. In the first two groups the missing outer slots are exactly the short diagonals just described. The ranges keep every bit needed on both sides of a cut, and the outgoing slots are the next incoming slots in absolute coordinates.

Count each assignment as a transition from its incoming to its outgoing state, retaining multiplicities. With row vectors define

$$
u_i=A B_0 U^i,\qquad v_i=u_i E,\qquad i=k-4.
$$

At the other end use the same construction rotated by a half-turn. The twelve slots transform by reversing the six $C$ bits and reversing the six concatenated $F,B$ bits, which exchanges first and last. Write $J$ for this permutation matrix. Matching assignments at the cut now yields exactly

$$
T(k+l,k)=v_i M^{l-1}J v_i^{\mathsf T}.
$$

Every full array determines one set of assignments and conversely compatible assignments determine all cells. This also holds when the two corner groups are consecutive.

**Finite identity for every width.** The script checks the vector relation

$$
u_8-2u_7+u_6-u_5+2u_4-u_3-u_2+u_1=0.
$$

Right multiplication by $U$ proves that $u_0,\ldots,u_7$ span the entire family. For $0\le i,j\le7$ put $f_{ij}(t)=v_i M^t Jv_j^{\mathsf T}$. The script checks

$$
\sum_{s=0}^7 q_s f_{ij}(t-s)=0,\qquad 8\le t\le93,
$$

for all 64 pairs. The union of the sources and destinations of $M$ contains 86 states. For $t\ge8$ every power in this sum has positive exponent, so all terms restrict to these 86 states. After factoring out $M^{t-8}$ the residual satisfies the corresponding Cayley–Hamilton recurrence. The 86 zero values prove vanishing for all $t\ge8$. Bilinearity and the span relation give the result for every $i=j=k-4$. Since $t=n-k-1$, the claimed recurrence holds for $n>k+8$.

**Sharpness.** The script checks $u_1\equiv u_2\pmod 2$, so $u_i$ is constant modulo two for $i\ge1$. At $t=7$ it checks odd residuals for $i=j=0$ and $i=j=1$. These imply failure at $n=k+8$ for every width in this argument.

Finally $Q=(1-x)H$ with $H=1-x-x^3+x^4-x^6$. The sextic is irreducible modulo two by trial division through degree three, hence irreducible over the rationals. The count is unbounded in $n$ for fixed $k$ because any one full diagonal may be set to one on an otherwise zero board. All seven possible single-diagonal four-by-four blocks and the zero block pass the test. Thus the reduced denominator must contain $H$. Applying the lag polynomial $H$ to $f_{ii}$ gives a constant for $t\ge7$ by the proven recurrence. The same two parity tests at $t=7$ give odd results for $H$, so this constant never vanishes. Hence the reduced denominator must contain $1-x$ as well. This proves order seven is minimal at every width.

## Sources and limits

The individual columns are [A190025](https://oeis.org/A190025) through [A190032](https://oeis.org/A190032). For example, the first numerator agrees with Colin Barker's empirical 2018 generating function. On 10 December 2026 a search for the identifiers, the commuting-window condition and indexed formalization projects located no earlier proof for the full range of widths. The claims in the source are empirical. No priority or peer-review claim is made.
