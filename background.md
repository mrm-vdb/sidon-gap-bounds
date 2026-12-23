# Density reduction and whole-cell bounds

## 1. Passage to a density

Pass to a subsequence realizing a finite liminf, translate $A$ to minimum zero, and set $D=\max A$. The $n(n-1)/2$ positive differences are distinct, so $D\ge n(n-1)/2$. Also $4D^2\le(t-1)tG(A)$ by Cauchy. Pass to a further subsequence where $D/n^2\to L>0$ and the empirical probability measures on $a/D$ converge weakly on $[0,1]$ to $\mu$.

The limiting measure has density $p\in L^2[0,1]$ with $\|p\|_2^2\le L$. Indeed, let $m=\lfloor n^{3/2}\rfloor$ and replace each atom by a uniform interval of length $m/D$ starting at it. The resulting density has squared norm at most
$$\frac{D}{n^2m^2}\left(nm+2\sum_{j=1}^{m-1}(m-j)\right)\le\frac{D}{n^2}(1+n/m)$$
by uniqueness of positive differences. Take a weakly convergent subsequence in the Hilbert space $L^2[0,2]$. Its limit represents $\mu$ since the intervals shrink, and the bound follows by weak lower semicontinuity.

Extend $p$ by zero. Write $H=p*p$ and $R(z)=\int p(x)p(x-z)\,dx$. The empirical measures of $s_i/D$ with mass $1/t$ converge to $H(y)\,dy$. Likewise the nonzero differences $E=(A-A)\setminus\{0\}$, scaled by $D$ and given mass $1/n^2$ each, converge to $R(z)\,dz$. Both assertions follow from product convergence and deletion or adjustment of the $n$ diagonal pairs. They hold for bounded step function tests since the limits have no atoms.

## Bounding the kernel on a whole interval

The following formulas are stated for a decreasing step coefficient $b$ reflected about 1, each window radius $c_j$, and a positive test weight $u$ reflected about $1/2$. In the six-step proof the coefficients are those of its witness.

For a transparent check let $F(v)=\int_0^v u$ with its argument clamped to $[0,1]$. Write $b_i$ for the successive values of $b$ on the intervals ending at $t_i\le1$, append a final zero, and put $d_i=b_i-b_{i+1}\ge0$. For any interval $[l,r]$ of $u$ in the left half, the following bounds hold for $x\in[l,r]$:
$$\begin{aligned}
\int b(x+y)u(y)\,dy &\le \sum_i d_i\{F(t_i-l)+F(t_i-1+r)\},\\
\int_{|x-y|\le c_j}u(y)\,dy &\ge F(l+c_j)-F(r-c_j).
\end{aligned}$$
The first follows by expanding $b$ into nested indicators near 0 and 2, using reflection of $u$ on the right. The second uses the intersection of the windows. The right half follows by reflection. These are one-sided bounds throughout each interval. Testing only at sample points would be insufficient.

