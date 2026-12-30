# 08 · Metropolis Algorithm

*Source: Lec 5.*

## Symbols in this note
| Symbol | Meaning |
|---|---|
| $f(x)$ | the **target** distribution: a probability **density** for continuous $x$ (a probability for discrete states). Only ratios are needed. See `00_symbols_and_terms.md` §1 |
| $o$, $n$ / $x_o$, $x'$ | old (current) and new (trial) state or value |
| $\alpha(o\to n)$ | probability of **proposing** $n$ when at $o$ |
| acc$(o\to n)$ | probability of **accepting** that proposal |
| $r$ | the ratio $\dfrac{f(n)\alpha(n\to o)}{f(o)\alpha(o\to n)}$ (here $r$ is not a distance) |
| $\Delta x_m$ | largest trial step |
| $u$ | uniform random number in (0,1) (here $u$ is not the pair potential) |
| $\Delta U=U_n-U_o$ | change in potential energy |

## What problem are we solving?
We need to generate random numbers (configurations) distributed as $f(x)$ when:
- $x$ is multidimensional, $f(x_1,\dots,x_n)$
- only **relative** probabilities are known: $f(\vec r^N)\propto e^{-\beta U}$, with the normalisation (partition function) unknown

Metropolis needs only ratios $f(n)/f(o)$, which makes it ideal for molecular simulation.

## Derivation of the acceptance rule
Detailed balance with $\pi=\alpha\cdot\text{acc}$:
$$
f(o)\,\alpha(o\to n)\,\text{acc}(o\to n)=f(n)\,\alpha(n\to o)\,\text{acc}(n\to o)
$$
$$
\frac{\text{acc}(o\to n)}{\text{acc}(n\to o)}=\frac{f(n)\,\alpha(n\to o)}{f(o)\,\alpha(o\to n)}\equiv r
$$
We design $\alpha$. Many choices of acc satisfy this. The Metropolis choice is
$$
\boxed{\text{acc}(o\to n)=\min\{1,\,r\}}
$$
**Check:**
- $r<1$: acc$(o\to n)=r$ and acc$(n\to o)=\min(1,1/r)=1$, so the ratio is $r$ ✓
- $r>1$: acc$(o\to n)=1$ and acc$(n\to o)=1/r$, so the ratio is $r$ ✓

**Symmetric proposal:** $x'=x_o+(2u-1)\Delta x_m$ (uniform in a window of width $2\Delta x_m$), so $\alpha(o\to n)=\alpha(n\to o)=\frac1{2\Delta x_m}$ and these cancel:
$$
\text{acc}(o\to n)=\min\left\{1,\frac{f(x')}{f(x_o)}\right\}
\quad\xrightarrow{\ f\propto e^{-\beta U}\ }\quad
\boxed{\text{acc}=\min\{1,e^{-\beta\Delta U}\}},\ \Delta U=U_n-U_o
$$
(Barker's rule, acc $=f(n)/[f(o)+f(n)]$, also obeys detailed balance, but it accepts less often.)

## Algorithm (Lec 5)
1. Start from $x_0$. Choose $\Delta x_m$ at the start.
2. Propose $x'=x_0+(2u-1)\Delta x_m$.
3. Compute $f(x_0)$ and $f(x')$.
4. Accept:
   - if $f(x')\ge f(x_0)$: **always accept**, $x_1=x'$
   - else $r=f(x')/f(x_0)$; draw $u\in(0,1)$; if $u<r$ accept ($x_1=x'$), **else reject ($x_1=x_0$)**
5. Repeat steps 2–4.

Sequence: $x_0,\ x_1,\ x_1,\ x_2,\ x_3,\ x_3,\ x_3,\dots$. A **rejected move repeats the old state, and that state is counted again** in averages. Skipping the repeats biases the distribution, because $\pi(o\to o)$ is part of the chain.

## Worked example
Target $f(x)\propto e^{-x^2/2}$, $x_o=0.5$, proposal $x'=1.2$:
$$
r=\exp\!\left[-\tfrac12(1.2^2-0.5^2)\right]=e^{-0.595}=0.552
$$
- $u=0.30<0.552$: accept, $x=1.2$
- $u=0.70>0.552$: reject, $x=0.5$ (and record $0.5$ again)

## Why it is suited to simulations
- Only **ratios** are needed, so the partition function cancels.
- It works in any dimension (move one particle at a time).
- It produces importance-sampled states, so $\langle A\rangle=\frac1M\sum A_j$.

## Exam points
- Derive acc $=\min(1,r)$ from detailed balance and check both cases.
- Show that the symmetric $\alpha$ cancels, giving $\min(1,e^{-\beta\Delta U})$.
- Rejected moves are recounted.
