# 06 · Importance Sampling

*Source: Lec 4 (end), Lec 5 (motivation for Metropolis).*

## What problem are we solving?
Uniform sampling wastes almost all points where the integrand is negligible. **Sample more often where the integrand matters**, and correct for the bias.

## The general trick
Choose a sampling pdf $w(x)>0$ with $\int w\,dx=1$:
$$
I=\int g(x)\,dx=\int\frac{g(x)}{w(x)}\,w(x)\,dx=\left\langle\frac gw\right\rangle_w
\quad\Rightarrow\quad
\boxed{I\approx\frac1M\sum_{j=1}^M\frac{g(x_j)}{w(x_j)},\qquad x_j\sim w}
$$

**Variance:**
$$
\sigma^2_{I}=\frac1M\left[\left\langle\left(\frac gw\right)^2\right\rangle_w-I^2\right]
$$
If $w=g/I$, then $g/w=I$ is constant and the **variance is zero**. Lesson: the closer $w$ is in shape to $g$, the smaller the error.

## Application to statistical mechanics
$$
\langle A\rangle=\int A(\vec r^N)\,\underbrace{\frac{e^{-\beta U(\vec r^N)}}{Z}}_{w(\vec r^N)}\,d\vec r^N,\qquad Z=\int e^{-\beta U}d\vec r^N
$$
Choose $w$ to be the Boltzmann distribution itself. Then $g/w=A$, and
$$
\boxed{\langle A\rangle\approx\frac1M\sum_{j=1}^MA(\vec r^N_j),\qquad \vec r^N_j\sim\frac{e^{-\beta U}}{Z}}
$$
- **The catch:** to sample from $e^{-\beta U}/Z$ directly we would need $Z$, which is unknown.
- **The solution:** the Metropolis algorithm generates states with this distribution using only **ratios** $e^{-\beta(U_n-U_o)}$, so $Z$ cancels.
- Consequence: importance sampling gives **averages**, not $Z$ itself. Free energies and $\mu$ need special methods, e.g. Widom insertion (Lec 6, not in your syllabus).

## Generating non-uniform random numbers (Lec 4)
From uniform $u\in(0,1)$:
1. **Inversion:** solve $F(x)=u$, where $F$ is the CDF, so $x=F^{-1}(u)$.
   *Why it works:* $P(x\le X)=P(u\le F(X))=F(X)$.
   Example: exponential $f=\lambda e^{-\lambda x}$ gives $x=-\ln(1-u)/\lambda$.
2. **Acceptance–rejection:** draw $x$ uniformly and accept it with probability $f(x)/f_{\max}$.
3. For molecular simulation (many dimensions, unknown normalisation), use the **Metropolis algorithm**.

## Exam points
- Derive $I=\langle g/w\rangle_w$ and the zero-variance argument.
- Why Boltzmann sampling makes $\langle A\rangle$ a plain average.
- Why we cannot sample it directly ($Z$ unknown), which leads to Markov chains and Metropolis.
