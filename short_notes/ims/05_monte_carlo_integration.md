# 05 · Monte Carlo Integration

*Source: Lec 4 "Random Numbers and Probability" (plus Lec 9 for the error formula).*

## What problem are we solving?
Statistical mechanics needs integrals such as
$$
\langle A\rangle=\frac{\int A(\vec r^N)\,e^{-\beta U}\,d\vec r^N}{\int e^{-\beta U}\,d\vec r^N}
$$
These are $3N$-dimensional. With grid quadrature using $m$ points per dimension, the cost is $m^{3N}$. For $N=100$ and $m=10$, that is $10^{300}$ evaluations. **Grids are hopeless; random sampling is not.**

## Probability toolkit (Lec 4)
- Discrete: $\sum_iP(x_i)=1$. Continuous: $f(x)\,dx$ = probability of a value in $[x,x+dx]$, with $\int_a^bf\,dx=1$.
- Moments: $\langle x\rangle=\int xf\,dx$, $\ \langle g\rangle=\int g(x)f(x)\,dx$

**Variance derivation:**
$$
\sigma^2=\sum_i(x_i-\langle x\rangle)^2P_i=\langle x^2\rangle-2\langle x\rangle\langle x\rangle+\langle x\rangle^2=\boxed{\langle x^2\rangle-\langle x\rangle^2}
$$
- Uniform on $(a,b)$: $f=C$, and normalisation $(b-a)C=1$ gives $f=\dfrac1{b-a}$. A PRNG gives uniform numbers on $(0,1)$.
- Gaussian: $f=\dfrac1{\sqrt{2\pi}\sigma}e^{-\frac12\left(\frac{x-\mu}{\sigma}\right)^2}$. About 68 % of values lie within $\mu\pm\sigma$.

## Simple-sampling MC integration
$$
I=\int_a^bg(x)\,dx=(b-a)\int_a^b g(x)\underbrace{\frac{1}{b-a}}_{f(x)}dx=(b-a)\,\langle g\rangle_{\text{uniform}}
$$
$$
\boxed{I\approx\frac{b-a}{M}\sum_{j=1}^{M}g(x_j),\qquad x_j\ \text{uniform on }(a,b)}
$$

## Error: why MC wins in high dimensions
The $M$ samples are independent, so the variance of their mean is (Lec 9: $\mathrm{Var}(\sum a_iX_i)=\sum a_i^2\mathrm{Var}X_i$ with $a_i=1/M$)
$$
\mathrm{Var}(\bar g)=\frac{\sigma_g^2}{M}\quad\Rightarrow\quad \boxed{\text{error}\propto\frac{\sigma_g}{\sqrt M}}
$$
The error is **independent of the dimension**. Grid errors grow with dimension.

**Tiny example** (hit or miss): throw $M$ points into the unit square and count the hits with $x^2+y^2<1$. Then $\pi\approx4\cdot\text{hits}/M$.

## Two ways to compute an average (Lec 4)
1. **Visit every state:** $\langle g\rangle=\sum_ig(x_i)P(x_i)$, or a midpoint grid $\sum g(x_i)f(x_i)\Delta x$.
   This wastes effort when $P$ is significant only for a few states. Example from the notes: $N=10^6$ states, but only $i=100,101,102$ have $P\ne0$ (0.1, 0.8, 0.1). Almost every evaluation contributes nothing.
2. **Draw states according to $P$** and average directly:
$$
\langle g\rangle\approx\frac1M\sum_{j=1}^{M}g(x_j)
$$
   This samples only where the probability matters. It is **importance sampling** (next note).

## Why simple sampling fails for liquids
In a dense fluid, a random configuration almost always contains overlapping atoms, so $e^{-\beta U}\approx0$. Uniform sampling spends almost all its effort on configurations with zero weight.

## Exam points
- Derive $\sigma^2=\langle x^2\rangle-\langle x\rangle^2$ and normalise the uniform pdf.
- Estimator $(b-a)\bar g$, error $\propto1/\sqrt M$, independent of dimension.
- Why the "sum over all states" method is inefficient.
