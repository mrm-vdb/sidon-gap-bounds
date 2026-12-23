# The mean square of gaps in a Sidon sumset

A Sidon set has distinct sums for all unordered pairs, including repeated summands. For an $n$-element Sidon set $A$ of integers, list $A+A$ as $s_1<\cdots<s_t$, where $t=n(n+1)/2$, and write $G(A)=t^{-1}\sum_{i<t}(s_{i+1}-s_i)^2$. Along every sequence with $n\to\infty$, we obtain
$$
 \liminf_{n\to\infty}G(A)
 \ge \frac{152910491032464648367873346597}{4999999999999991210001021150}
 >30.58209.
$$
This strengthens a constant. [Erdős 153](https://www.erdosproblems.com/153) asks whether the liminf is infinite. Our method does not settle this.

## 1. Signed interactions

Let $B=A+A$, $t=n(n+1)/2$ and $E=(A-A)\setminus\{0\}$. Define $P_j(S)$ as the number of ordered pairs in $S$ with difference $j>0$, and put
$$
 W=(40,26,8,-4,-6,-2),\qquad T(S)=\sum_{j=1}^6 W_jP_j(S).
$$
For each fixed $j>0$ the difference-of-sums identity gives $4P_j(B)=P_j(E)+O(n)$. Indeed, the ordered sum representation function equals $2{\bf1}_B-{\bf1}_{2\cdot A}$ and the ordered difference representation function is $\mathbf1_E+n{\bf1}_{\{0\}}$. Their autocorrelations are identical by regrouping quadruples. The cross terms and the diagonal-set autocorrelation cost $O(n)$, and the zero-zero term vanishes for positive $j$. Thus $4T(B)=T(E)+O(n)$ even with the two signs in the weights.

## 2. Two local inequalities

Consider a binary sequence representing membership in $E$. Immediately before site $x$ record in the six bits of $u$ whether $x-1,\ldots,x-6$ belong to $E$, nearest first. Write $w(u)=\sum_{j=1}^6 W_j{\rm bit}_{j-1}(u)$. Reading $z={\bf1}_E(x)$ changes the state to $v=(2u+z)\bmod 64$. For each of the following pairs $(c,d)$ there is an integer-valued potential $V$ on states with
$$ z w(u)\ge cz-d+V(v)-V(u),$$
$$
 (c,d)=(-6,0),(4,2),(36,10),(41,12),(83,33),(88,36),(120,60),(130,68).
$$

For $B$ visit its points in increasing order. Immediately after a point, bit zero is set, and the remaining five bits record the five preceding sites. Crossing a gap of length $g\ge1$ changes the state to $v=(2^g u+1)\bmod64$. The charge for pairs ending at the new point is $w(2^{g-1}u)$. For every listed $(a,b)$ there is a bounded integer potential $V$ with
$$
 5g^2-w(2^{g-1}u)\ \ge\ ag-b+V(v)-V(u),$$
$$
 (a,b)=(47,104),(51,124),(63,196)
 \quad\text{or}\quad (5(2k+1),5k(k+1)),\quad k\ge7.
$$

These statements are finite integer inequalities. The [local checker](local6.py) starts each potential at zero and relaxes each edge by replacing the destination value with the minimum of its current value and the source value plus the edge cost. It then verifies every edge inequality explicitly. This requires no theorem about the convergence of the relaxation algorithm. For the first three pairs and $k=7$, gaps at least 10 have the same destination and zero charge as gap 9, with increasing $5g^2-ag+b$. For $k>7$ take potential zero. At $g\le6$ the slack $5(g-k)(g-k-1)$ is minimized over $k\ge7$ at 7 and the checker verifies this suffices. For larger $g$ the charge vanishes.

On any fixed finite partition of the normalized sum domain and normalized difference domain we may select an allowed pair separately on each interval. Each sum of potential differences telescopes over a consecutive run of edges and so changes the total by only $O(1)$ as $n$ grows. Use the left endpoint of each gap to assign its interval in $B$. For $E$ process every site from $-D$ to $D$, including vacant sites, where $D=\max A-\min A$.

## 3. Limiting inequality and exact check

Pass to a bounded-mean-square subsequence, with $D/n^2\to L$, density $p$ on $[0,1]$ satisfying $\|p\|_2^2\le L$, sum density $H=p*p$ and difference density $R=p*\tilde p$ as in [the density reduction](background.md). Choose $a,b$ on $[0,2]$ symmetric about one and $c,d$ on $[-1,1]$ symmetric about zero. The potential inequalities imply
$$
 G\ \ge\ \frac{2L}5\int_0^2 a-\frac15\int_0^2 bH
 +\frac1{10}\int_{-1}^1 c R-\frac{L}{10}\int_{-1}^1 d
 =M L-\iint K(x,y)p(x)p(y)\,dx\,dy
$$
for the limiting mean square $G$. The factors come from $D/t\to2L$, $T(B)/(5t)=T(E)/(20t)+o(1)$ and $n^2/t\to2$. Here
$$
 M=\frac45\int_0^1 a-\frac15\int_0^1 d,\qquad
 K(x,y)=\frac{b(x+y)}5-\frac{c(x-y)}{10}.
$$
The choices in [the witness](six40000.txt) have $K\ge(208-130)/10>0$. If a strictly positive bounded step function $u$ satisfies
$M u(x)\ge\int(K(x,y)+C)u(y)\,dy$
and is bounded away from zero, the weighted inequality $2p(x)p(y)\le p(x)^2u(y)/u(x)+p(y)^2u(x)/u(y)$ gives $G\ge C$.

[The exact checker](exact6.py) reads all interval endpoints in units of $1/S$. The first row contains $S$ and seven decreasing positive window radii. Start with $(c,d)=(-6,0)$ and add each successive difference of the two slopes and offsets on its window. The next row gives the two interval counts. The first list supplies right endpoints and $k$ for the values of $(a,b)$, indexing the first three pairs by $4,5,6$. The last list supplies right endpoints and positive values of $u$ on $[0,1/2]$, reflected on the other half. As before, each increasing window contribution is bounded below using the common intersection, while each positive contribution from the decreasing $b$ is bounded above using the union over a whole test interval. The whole-cell bound is the one in [the whole-cell estimates](background.md) with the seven windows replacing the original two. The checker scales both $M$ and $K$ by 10 throughout and divides by 10 at the end. There are 737 kernel intervals and 39,916 test intervals per half. Only the displayed decimal uses floating point.

~~~powershell
python -I exact6.py six40000.txt
~~~
