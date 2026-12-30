# 07 · Markov Chains

*Source: Lec 5 "Metropolis Algorithm" (Markov process part).*

## Symbols in this note
| Symbol | Meaning |
|---|---|
| $o$, $n$ | **old** (current) state and **new** state |
| $p(o)$ | **probability** of being in state $o$ (a pure number; $\sum_op(o)=1$). For continuous states it becomes a density $f(o)$ (notes 08, 09); see `00_symbols_and_terms.md` §1 |
| $p_k(o)$ | the probability of state $o$ after $k$ steps of the chain |
| $\pi(o\to n)$ | **transition probability**: chance the next state is $n$, given the current state is $o$ |
| $\alpha(o\to n)$ | chance of **proposing** the move $o\to n$ |
| acc$(o\to n)$ | chance of **accepting** the proposed move |

> Earlier versions of this note used $\rho$ for $p$. $\rho$ is kept for number density $N/V$ in the other notes.

## What problem are we solving?
We want a **sequence** of states whose long-run frequency equals a target distribution $p(o)$ (e.g. Boltzmann), without knowing its normalisation.

## Definition
A stochastic sequence $x_1,x_2,\dots$ is **Markov** if the next state depends only on the current one:
$$P\{X_{n+1}=x_{n+1}\mid x_n,x_{n-1},\dots,x_1\}=P\{X_{n+1}=x_{n+1}\mid x_n\}$$
The transition probability combines proposing and accepting:
$$\pi(o\to n)=\alpha(o\to n)\cdot\text{acc}(o\to n)\quad(n\ne o),\qquad
\pi(o\to o)=1-\sum_{n\ne o}\pi(o\to n)$$
$\pi(o\to o)$ is the chance of **staying**, i.e. a rejected move. Each row of $\pi$ sums to 1, because from any state the next step must land somewhere.

## Stationary distribution
At equilibrium the distribution must not change from one step to the next. Requiring $p_{k+1}=p_k$:
$$p(n)=\sum_op(o)\,\pi(o\to n)\qquad\text{(global balance; in matrix form }p=p\,\pi\text{, eigenvalue 1)}$$
Using $\sum_o\pi(n\to o)=1$, multiply the left side by it:
$$\sum_o\Big[p(o)\pi(o\to n)-p(n)\pi(n\to o)\Big]=0$$
**Detailed balance** (microscopic reversibility) sets **each term** to zero:
$$\boxed{p(o)\,\pi(o\to n)=p(n)\,\pi(n\to o)}$$
In words: the flow from $o$ to $n$ equals the flow from $n$ to $o$. It is **sufficient, not necessary**: a stronger condition that is easier to impose. (In the notes: "the condition is hard to implement, hence we impose a stronger condition.")

Also needed: the chain must be **ergodic** (every state reachable, no periodic cycles). Then it converges to the unique $p$ from **any** starting point.

## Worked example 1: a given 2-state chain
$$\pi=\begin{pmatrix}0.9&0.1\\0.2&0.8\end{pmatrix}\quad(\text{rows: from }A,B;\ \text{columns: to }A,B)$$
- Stationary: $p_A=0.9p_A+0.2p_B$, so $p_A=2p_B$, giving $p=(\tfrac23,\tfrac13)$.
- Detailed balance check: $\tfrac23(0.1)=\tfrac13(0.2)$ ✓
- Start at $(1,0)$: $(0.9,0.1)\to(0.83,0.17)\to(0.781,0.219)\to\dots\to(0.667,0.333)$. The starting state is forgotten.

## Worked example 2: building the chain with Metropolis
States $A$ ($E_A=0$) and $B$ ($E_B=kT\ln2$, so $e^{-\beta\Delta E}=\tfrac12$). Propose "the other state" with probability 1.
- From $A$: acc $=\min\{1,\tfrac12\}=\tfrac12$, so $\pi(A\to B)=\tfrac12$ and $\pi(A\to A)=\tfrac12$ (rejected, stay).
- From $B$: acc $=\min\{1,2\}=1$, so $\pi(B\to A)=1$ and $\pi(B\to B)=0$.
$$\pi=\begin{pmatrix}\tfrac12&\tfrac12\\1&0\end{pmatrix}\ \Rightarrow\ p_B=\tfrac12p_A\ \Rightarrow\ p=(\tfrac23,\tfrac13)=\text{Boltzmann}\ \checkmark$$
If rejections are **not** recounted, the recorded sequence becomes $A,B,A,B,\dots$ (50 % $A$), which is wrong. Rejections are exactly the extra time spent in the low-energy state.

## Practical consequences
- Early steps remember the initial configuration. **Discard an equilibration period.**
- Successive states are **correlated**. Errors need block averaging (Lec 9, not in syllabus).
- MC "time" (steps) is not physical time, so a Markov chain gives no dynamics.

## Exam points
- Markov property; $\pi=\alpha\times\text{acc}$; the diagonal $\pi(o\to o)$ means rejection.
- Derive detailed balance from stationarity; say it is sufficient but not necessary.
- Ergodicity is required; build a 2-state Metropolis chain and find $p$.
