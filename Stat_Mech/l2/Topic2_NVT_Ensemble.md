# Topic 2 — The Canonical (NVT) Ensemble

**Read through the CH236 Ensembles notes (§1.1–1.5, pages 5–34), every equation explained**

*CH236 Statistical Thermodynamics · Topic 2, part 1 (NVT). μVT, NVE and NPT follow in part 2.*

*Contents*

0. [What this topic is about, and notation](#0)
1. [Counting arrangements (§1.1, Eqs. 1.1–1.5)](#1)
2. [What an ensemble is; the two postulates (§1.2, Eq. 1.6)](#2)
3. [Building the canonical ensemble (§1.2.1, Eqs. 1.7–1.8)](#3)
4. [Counting the members: occupation vectors (Eqs. 1.9–1.13)](#4)
5. [The general formulas (Eqs. 1.14–1.18)](#5)
6. [One occupation vector takes over (Eq. 1.19)](#6)
7. [ln Ω and Stirling's approximation (Eq. 1.20)](#7)
8. [Lagrange multipliers (§1.2.2, Eqs. 1.21–1.23)](#8)
9. [The Boltzmann distribution (Eqs. 1.24–1.29)](#9)
10. [Average energy and the partition function (Eqs. 1.30–1.33)](#10)
11. [Particle in a box (§1.2.3, Eqs. 1.34–1.37)](#11)
12. [Finding β from the pressure (§1.2.4, Eqs. 1.38–1.42)](#12)
13. [The thermal de Broglie wavelength; E and P from Q (Eqs. 1.43–1.48)](#13)
14. [Where entropy comes from](#14)
15. [The Helmholtz free energy A = −kT ln Q (Eq. 1.49)](#15)
16. [All thermodynamic properties from A (Eqs. 1.50–1.55)](#16)
17. [N particles: the distinguishable case (§1.3, Eqs. 1.56–1.58)](#17)
18. [Why energies add; q = q_tr q_rot q_vib (Eqs. 1.59–1.62)](#18)
19. [Indistinguishable particles and the N! (Eqs. 1.63–1.65)](#19)
20. [When is the N! valid? (Eqs. 1.66–1.69)](#20)
21. [The Einstein crystal (§1.4.1, Eqs. 1.70–1.71)](#21)
22. [Gas adsorption on a surface](#22)
23. [The ideal gas (§1.4.2, Eqs. 1.72–1.75)](#23)
24. [The rigid rotor](#24)
25. [Phase-space integrals (§1.5, Eqs. 1.76–1.83)](#25)
26. [The harmonic oscillator from phase space (Eqs. 1.84–1.85)](#26)
27. [Summary, typos in the notes, common slips, practice problems](#27)

---

<a name="0"></a>

# 0. What this topic is about, and notation

**The problem.** A lab measures a few numbers — pressure, temperature, density. Underneath are ~10²³ molecules, each in its own state. Statistical thermodynamics connects the two: from the **allowed energy levels** of a system it predicts the **measurable properties**.

**The plan of the notes (and of this file):**

1. Learn to **count** arrangements (§1).
2. Imagine many copies of the system — an **ensemble** — and state two postulates (§2).
3. Build the **canonical ensemble** (fixed $N$, $V$, $T$), count its arrangements, and find the **most probable** one (§3–§8).
4. Out comes the **Boltzmann distribution** $p_j = e^{-\beta E_j}/Q$ and the **partition function** $Q$ (§9–§10).
5. Identify $\beta = 1/kT$ and connect $Q$ to thermodynamics: $A = -kT\ln Q$ (§11–§16).
6. Apply it: $N$ particles, the $N!$, crystals, adsorption, ideal gas, rotors (§17–§24).
7. Rewrite everything as **phase-space integrals**, which can include interactions (§25–§26).

**Notation** (every symbol is defined again where it first appears)

| Symbol | Meaning |
|---|---|
| $\eta$ | number of members (copies) in the ensemble |
| $n_i$ | number of **members** in energy level $E_i$ (not particles) |
| $E_j$ | energy of a whole member in quantum state $j$ |
| $\Omega$ | number of arrangements (ways); later the degeneracy |
| $\mathbf n^{(i)}$ | occupation vector $\{n_1, n_2, \dots\}$; superscript labels *which* vector |
| $p_j$ | probability that a member is in state $j$ |
| $\bar C$ | ensemble average of property $C$ |
| $N$, $V$, $T$ | particles per member, volume, temperature |
| $k$ | Boltzmann's constant, $1.381\times10^{-23}$ J/K |
| $\beta$ | Lagrange multiplier, found to be $1/kT$ |
| $Q$ | partition function of the whole system; $q$ for one particle |
| $h$ | Planck's constant, $6.626\times10^{-34}$ J·s |
| $\Lambda$ | thermal de Broglie wavelength $h/\sqrt{2\pi mkT}$ |
| $A$, $S$, $\mu$ | Helmholtz free energy, entropy, chemical potential |
| $\Theta$, $\Theta_r$ | vibrational and rotational temperatures |
| $\sigma$ | symmetry number |
| $\mu$ (in §21, §24, §26) | **reduced mass** — not the chemical potential |

---

<a name="1"></a>

# 1. Counting arrangements (§1.1, Eqs. 1.1–1.5)

The notes' first sentence: ensembles are about **how things are distributed among energy levels**. That is a counting problem, so the notes first practise counting with coloured balls.

## 1.1 One box (Eqs. 1.1–1.4)

**A box with 5 spaces: 2 red, 2 blue, 1 green.** Balls of one colour are identical.

- Pick a space at random: $p_R = 2/5$, $p_B = 2/5$, $p_G = 1/5$ (sum = 1).
- Number of arrangements:

$$\Omega = \frac{5!}{2!\,2!\,1!} = \frac{120}{4} = 30 \qquad\text{(Eq. 1.1)}$$

**Why the formula works.** If all 5 balls were different there would be $5! = 120$ orders (5 choices for space 1, 4 for space 2, …). Swapping the two reds gives the same picture, so every real arrangement was counted $2!$ times — divide by $2!$; same for blue ($2!$) and green ($1! = 1$).

**Only 2 blue balls, 3 spaces empty** — treat "empty" as a third colour:

$$\Omega = \frac{5!}{2!\,(5-2)!} = \frac{120}{2\times6} = 10 \qquad\text{(Eq. 1.2)}$$

**General rules.** $N$ spaces, $M$ colours, $n_i$ balls of colour $i$, all filled:

$$\Omega = \frac{N!}{n_1!\,n_2!\cdots n_M!} \qquad\text{(Eq. 1.3)}$$

$n$ balls of one colour, $N - n$ spaces empty (Eq. 1.3 with two "colours", ball and empty):

$$\Omega = \frac{N!}{n!\,(N-n)!} \qquad\text{(Eq. 1.4)}$$

$0! = 1$ (one way to arrange nothing). Two-type counts are **binomial coefficients** ("$N$ choose $n$"); more types give **multinomial coefficients**.

> **Typo:** Figure 1.1 prints $5!/(2!\,2!\,1!) = 15$; the correct value is **30** (used later in Eq. 1.11).

![Eq. 1.1: three of the 30 arrangements; Eq. 1.2: all 10 arrangements of 2 blue balls](figures/fig01_ball_arrangements.png)

## 1.2 Three boxes and Ω-weighted averages (Eq. 1.5)

Three boxes of 5 spaces, each a different mix. Allowing every arrangement of every box, what is the chance a randomly picked ball is red?

| Box | Contents | $\Omega^{(i)}$ |
|---|---|---|
| 1 | 2 red, 2 blue, 1 green | $5!/(2!\,2!\,1!) = 30$ |
| 2 | 3 red, 1 blue, 1 green | $5!/(3!\,1!\,1!) = 20$ |
| 3 | 4 red, 1 green | $5!/(4!\,1!) = 5$ |

**Why Ω is a weight.** List all $30 + 20 + 5 = 55$ arrangements and pick one at random, every arrangement equally likely: a box-1 arrangement comes up 30/55 of the time, box 3 only 5/55. **A box with more arrangements counts more.**

![The three boxes and their share of the 55 arrangements](figures/fig02_three_boxes.png)

$$\bar n_R = \frac{30\times2 + 20\times3 + 5\times4}{55} = \frac{140}{55}, \quad \bar n_B = \frac{80}{55}, \quad \bar n_G = \frac{55}{55} \qquad\text{(Eq. 1.5)}$$

Check: $(140 + 80 + 55)/55 = 5$ balls per arrangement ✓. Probabilities: divide by 5:

$$p_R = \frac{140}{275} = 0.509, \qquad p_B = \frac{80}{275} = 0.291, \qquad p_G = \frac{55}{275} = 0.200$$

**Where 275 comes from:** 55 arrangements × 5 spaces = 275 balls side by side; 140 red, 80 blue, 55 green.

> **Typo:** the notes print $p_G = n_W/5$; it is $p_G = \bar n_G/5$.

Ignoring the weights would give $(2+3+4)/3 = 3$ red, $p_R = 0.6$ — wrong, because box 3 has only 5 arrangements.

**Why this matters:** §1.2.1 repeats exactly this calculation with balls → ensemble members, colours → energy levels, boxes → occupation vectors.

---

<a name="2"></a>

# 2. What an ensemble is; the two postulates (§1.2, Eq. 1.6)

## 2.1 Definitions

> *An ensemble is a collection of sub-systems or members where each member is a thermodynamic replica of the macroscopic system of interest.*

- **Member** = one imaginary **copy** of the system.
- **Thermodynamic replica** = same macroscopic properties (pressure, density, internal energy…).
- **Canonical member:** fixed $N$, $V$, $T$. It samples quantum states with energies $E_j$ (energy of the **whole** member, all $N$ particles). The notes borrow $E_j$ from quantum mechanics for simple systems (particle in a box, oscillator, rotor) — no quantum mechanics is taught.

**"Sample" = visit, or be found in.** Over time a member moves between allowed states (time sense); at one instant the members together show a sample of the states (ensemble sense). In MD/MC: **good sampling** = all relevant states visited in the right proportions; **poor sampling** = stuck in some, so averages are wrong even if each frame is correct.

## 2.2 Macroscopically similar, microscopically different

- **Microscopically different:** at any instant each member is in its own microstate.
- **Macroscopically similar:** watched long enough, every member gives the same property values.

![Two-state example: ensemble snapshot vs one member over time; both give 0.5](figures/fig03_ensemble_vs_time.png)

**Ensemble average** $\bar C$ = value of $C$ averaged over members at one instant. It needs the fraction of members in each level, $p_j$: $\bar C = \sum_j p_j C_j$. **"Determining this probability distribution is the central problem in the theory of ensembles."**

## 2.3 The two postulates

**Postulate 1 — equal a priori probabilities.** For an **isolated system with fixed total energy**, every accessible state is equally probable ("a priori" = before any other information). Two states → 0.5 each. Classically: the system visits every point of its constant-energy surface with equal frequency.

**Postulate 2 — the ergodic hypothesis.** Ensemble average = long-time average:

$$\bar C = \lim_{T\to\infty}\frac{1}{T}\int_0^{T} C(t)\,dt \qquad\text{(Eq. 1.6)}$$

- $C(t)$: property at time $t$ on **one** system; **$T$ here is the observation time, not temperature**.
- $\frac1T\int_0^T C\,dt$ = area under the curve ÷ duration = time average.
- Why needed: experiments and MD measure time averages on one system; theory computes ensemble averages over copies.

**Example:** one member watched 20 s spends 6 s in state 2 ($C = 1$ there, 0 otherwise): time average $= 6/20 = 0.3$, so ~30% of members are in state 2 at any instant. For a 1/0 property, the average is just the fraction of time (or of members) with "yes".

---

<a name="3"></a>

# 3. Building the canonical ensemble (§1.2.1, Eqs. 1.7–1.8)

## 3.1 Walls and construction

| Wall around each member | Meaning | Effect |
|---|---|---|
| **Diathermal** | heat passes | $E$ of a member fluctuates |
| **Impermeable** | no particles pass | $N$ fixed |
| **Rigid** | does not move | $V$ fixed |

"Common walls" — neighbours share walls, so members exchange energy.

1. **Build** $\eta$ members (Figure 1.3 draws 16).
2. **Immerse** the collection in an infinite heat bath at $T$ (so large its own $T$ does not change) until every member is at $T$.
3. **Isolate** the collection with **adiabatic** walls → its **total energy $E_T$ is fixed**.

Inside, members still trade energy; the other $\eta - 1$ members act as each member's heat bath, so each still behaves as NVT. **Why isolate?** Postulate 1 needs an isolated system with fixed energy — the **supersystem** (whole collection) now is one.

![Three stages: build, heat bath, isolate](figures/fig04_building_ensemble.png)

## 3.2 The two constraints

$n_i$ = number of **members** in energy level $E_i$ (energy of a whole member).

$$\sum_i n_i = \eta \qquad\text{(Eq. 1.7: number of members fixed)}$$

$$\sum_i n_i E_i = E_T \qquad\text{(Eq. 1.8: total energy fixed)}$$

**$n_i$ counts members, not particles.** Every member has the same $N$; what differs is its **energy**, because members trade energy through the diathermal walls.

| Symbol | Counts | Same for every member? |
|---|---|---|
| $N$ | particles inside one member | yes (impermeable walls) |
| $\eta$ | members in the ensemble | — |
| $n_i$ | members currently in level $E_i$ | — (changes as energy flows) |

![n_i counts members by energy level; every member has N = 100](figures/fig05_ni_counts_members.png)

**Worked example.** $\eta = 16$; $E = 0, 1, 2$ units; $E_T = 10$:

| $\{n_1, n_2, n_3\}$ | sum (Eq. 1.7) | energy (Eq. 1.8) | allowed? |
|---|---|---|---|
| {8, 6, 2} | 16 | 0 + 6 + 4 = 10 | yes |
| {7, 8, 1} | 16 | 0 + 8 + 2 = 10 | yes |
| {6, 10, 0} | 16 | 10 | yes |
| {6, 8, 2} | 16 | 12 | no |
| {8, 6, 3} | 17 | — | no |

Many distributions are allowed; as members swap energy the supersystem moves among them.

---

<a name="4"></a>

# 4. Counting the members: occupation vectors (Eqs. 1.9–1.13)

$$\Omega = \frac{\eta\,!}{n_1!\,n_2!\,n_3!\cdots} \qquad\text{(Eq. 1.9)}$$

Eq. 1.3 again with spaces → members, colours → energy levels. **"Virtually label each member"**: number the members #1…#η; they play the role of the numbered spaces, and the level each is in plays the role of the colour. Ω = number of ways to **decide which members are in which level** for given counts $n_i$.

**Occupation vector** $\mathbf n^{(i)} = \{n_1, n_2, n_3, \dots\}$ — one list of counts. Notation trap: in $n_i$ the subscript is the **level**; in $\mathbf n^{(i)}$ the bracketed superscript labels **which vector**.

**The notes' example** (Reading 2's balls renamed; $\eta = 5$): $\{2,2,1\}$, $\{3,1,1\}$, $\{4,0,1\}$ with $\Omega = 30, 20, 5$ (Eqs. 1.11–1.12; the notes write $4!\,1!\,1!$ for the last, same value since $0! = 1$).

![One labelled assignment of each occupation vector](figures/fig06_occupation_vectors.png)

$$\bar n_1 = \frac{30\times2 + 20\times3 + 5\times4}{55} = \frac{140}{55}, \quad \bar n_2 = \frac{80}{55}, \quad \bar n_3 = \frac{55}{55} \qquad\text{(Eq. 1.10)}$$

$$p_j = \frac{\bar n_j}{\eta}: \quad p_1 = 0.509, \; p_2 = 0.291, \; p_3 = 0.200 \qquad\text{(Eq. 1.13)}$$

> **Caution:** Eq. 1.8 gives $E_T = 2E_1 + 2E_2 + E_3$, $3E_1 + E_2 + E_3$ and $4E_1 + E_3$ for the three vectors — equal only if $E_2 = E_1$. The example shows the *procedure*; the procedure is correct.

**A consistent example.** $\eta = 5$; $E = 0, 1, 2$; $E_T = 2$. Energy 2 = 1 + 1 → $\{3, 2, 0\}$, $\Omega = 5!/(3!\,2!) = 10$; or = 2 → $\{4, 0, 1\}$, $\Omega = 5$. Then $\bar n_1 = (10\times3 + 5\times4)/15 = 3.33$, $p_1 = 0.667$, $p_2 = 0.267$, $p_3 = 0.067$.

---

<a name="5"></a>

# 5. The general formulas (Eqs. 1.14–1.18)

$$\bar n_j = \frac{\sum_i \Omega(\mathbf n^{(i)})\,n_j(\mathbf n^{(i)})}{\sum_i \Omega(\mathbf n^{(i)})} \qquad\text{(Eq. 1.14)}$$

$\sum_i$ runs over **all allowed occupation vectors**; $\Omega$ is the weight; $n_j(\mathbf n^{(i)})$ = members in level $j$ in vector $i$ (e.g. $n_1(\{3,1,1\}) = 3$). Eq. 1.10 is Eq. 1.14 written out (30×2 + 20×3 + 5×4 = 140 over 55).

$$p_j = \frac{\bar n_j}{\eta} \qquad\text{(Eq. 1.15)}$$

$$\bar C = \frac{\sum_j C_j\,p_j}{\sum_j p_j} \;\text{(1.16)}, \qquad \bar P = \frac{\sum_j P_j\,p_j}{\sum_j p_j} \;\text{(1.17)}, \qquad \bar E = \frac{\sum_j E_j\,p_j}{\sum_j p_j} \;\text{(1.18)}$$

$C_j$ = value of $C$ in level $j$; the bottom $\sum p_j = 1$. (The notes print $\sum_i$ in the bottom of 1.16; it is over $j$.)

**The whole chain, consistent example** ($\eta = 5$, $E = 0,1,2$, $E_T = 2$):

```
Ω for each allowed vector (1.9)    {3,2,0} → 10     {4,0,1} → 5
Average members per level (1.14)   n̄1 = 3.33   n̄2 = 1.33   n̄3 = 0.33
Probability p = n̄/η (1.15)         p1 = 0.667  p2 = 0.267  p3 = 0.067
Average property (1.16–1.18)       Ē = 0×0.667 + 1×0.267 + 2×0.067 = 0.4 = E_T/η ✓
```

> *Eqs. 1.17 and 1.18 provide a connection between the microscopic states … and the macroscopic properties. This is the main goal of developing the ensemble theory.*

But Eq. 1.15 needs a sum over **every** allowed vector — astronomically many for a real ensemble.

---

<a name="6"></a>

# 6. One occupation vector takes over (Eq. 1.19)

> *… when we take the limit of large $\eta$ it can be shown that the summation is dominated by one single occupation vector … $\mathbf n^*$.*

**$\mathbf n^*$ = the vector with the largest Ω = the most probable distribution** (the supersystem is isolated, so by Postulate 1 every arrangement is equally likely; more arrangements = more likely).

Numerical demonstration (levels 0, 1, 2; $E_T = 0.4\eta$):

| $\eta$ | allowed vectors | $\mathbf n^*$ | $p_j$ from full sum | $p_j$ from $\mathbf n^*$ alone |
|---|---|---|---|---|
| 5 | 2 | {3, 2, 0} | 0.667, 0.267, 0.067 | 0.600, 0.400, 0 ✗ |
| 50 | 11 | {34, 12, 4} | 0.680, 0.240, 0.080 | 0.680, 0.240, 0.080 |
| 5,000 | 1,001 | {3409, 1182, 409} | 0.6819, 0.2363, 0.0819 | 0.6818, 0.2364, 0.0818 |
| 50,000 | 10,001 | {34093, 11814, 4093} | 0.6819, 0.2363, 0.0819 | identical ✓ |

![Weight of each occupation vector vs n1/η: the peak narrows as η grows](figures/fig07_nstar_dominates.png)

**What "dominated" really means.** The single largest vector does *not* hold most of the weight by itself (its share is 31% at η = 50, 1% at 50,000). But **every vector with noticeable weight has the same fractions $n_j/\eta$ as $\mathbf n^*$** — the spread in $n_1/\eta$ is ±0.026, ±0.008, ±0.0026, ±0.0008 for η = 50, 500, 5,000, 50,000 (shrinking as $1/\sqrt\eta$). So averaging over them equals using $\mathbf n^*$ alone. With 5 members it fails (fractions 0.6 vs 0.8 both matter).

$$p_j = \lim_{\eta\to\infty}\frac{1}{\eta}\frac{\sum_i \Omega(\mathbf n^{(i)})\,n_j(\mathbf n^{(i)})}{\sum_i \Omega(\mathbf n^{(i)})} = \frac{1}{\eta}\frac{\Omega(\mathbf n^*)\,n_j(\mathbf n^*)}{\Omega(\mathbf n^*)} = \frac{n_j^*}{\eta} \qquad\text{(Eq. 1.19)}$$

$\Omega(\mathbf n^*)$ cancels top and bottom — we only need **which** vector it is. **New task:** maximise Ω subject to Eqs. 1.7 and 1.8.

---

<a name="7"></a>

# 7. ln Ω and Stirling's approximation (Eq. 1.20)

**Why maximise $\ln\Omega$:** (1) $\ln$ is increasing, so the same vector wins (Ω = 10, 5 → ln Ω = 2.303, 1.609); (2) products become sums; (3) after Stirling it becomes a smooth function we can differentiate ($n!$ only exists for whole numbers).

**Stirling:** $\ln N! \approx N\ln N - N$ (the notes print "$N! = N\ln N - N$" — the "ln" is missing on the left).

*Where it comes from:* $\ln N! = \ln1 + \ln2 + \cdots + \ln N$ = bars of height $\ln k$ ≈ area under $\ln x$ $= [x\ln x - x]_1^N = N\ln N - N + 1$.

![ln 10! as bars vs the area under ln x](figures/fig08_stirling.png)

| $N$ | exact $\ln N!$ | $N\ln N - N$ | error |
|---|---|---|---|
| 10 | 15.10 | 13.03 | 14% |
| 100 | 363.74 | 360.52 | 0.9% |
| 1,000 | 5,912.1 | 5,907.8 | 0.07% |
| 10⁶ | 12,815,518 | 12,815,511 | 0.00006% |

**Deriving Eq. 1.20:**

$$\ln\Omega = \ln\eta! - \sum_i \ln n_i! \approx (\eta\ln\eta - \eta) - \sum_i (n_i\ln n_i - n_i) = \eta\ln\eta - \eta - \sum_i n_i\ln n_i + \sum_i n_i$$

and $\sum_i n_i = \eta$ (Eq. 1.7) cancels the $-\eta$:

$$\ln\Omega = \eta\ln\eta - \sum_i n_i\ln n_i \qquad\text{(Eq. 1.20)}$$

Check: η = 50, {34, 12, 4}: exact 36.73 vs 40.34; η = 5,000: 4026.2 vs 4034.4 (0.2%).

---

<a name="8"></a>

# 8. Lagrange multipliers (§1.2.2, Eqs. 1.21–1.23)

**Purpose:** find the maximum of a function $f$ when the variables are tied by a constraint $g = 0$.

**Notes' example — largest rectangle in a unit circle.** Corner at $(x, y)$: area $f = 4xy$; constraint $g = x^2 + y^2 - 1 = 0$. (Setting $\partial f/\partial x = 0$ alone gives $x = y = 0$ — useless; the circle ties $x$ and $y$.) By trial along the circle:

| $x$ | 0.3 | 0.5 | 0.6 | **0.707** | 0.8 | 0.9 |
|---|---|---|---|---|---|---|
| area $4x\sqrt{1-x^2}$ | 1.145 | 1.732 | 1.920 | **2.000** | 1.920 | 1.569 |

**Recipe:** $u = f - \lambda g = 4xy - \lambda(x^2 + y^2 - 1)$; set all partial derivatives to zero:

$$\frac{\partial u}{\partial x} = 4y - 2\lambda x = 0, \quad \frac{\partial u}{\partial y} = 4x - 2\lambda y = 0, \quad \frac{\partial u}{\partial\lambda} = x^2 + y^2 - 1 = 0 \qquad\text{(Eq. 1.21)}$$

(the last is just the constraint). From the first two, $\lambda = 2y/x = 2x/y$ → $y = x$; constraint → $x = y = 1/\sqrt2$; $\lambda = 2$. **The best rectangle is a square.**

![The constant-area curve 4xy = 2 touches the circle at the best corner](figures/fig09_lagrange_circle.png)

**Why it works:** at the maximum the curve of constant $f$ just **touches** the constraint curve, so their gradients are parallel: $\nabla f = \lambda\nabla g$, i.e. $(4y, 4x) = \lambda(2x, 2y)$ — the first two lines of Eq. 1.21.

**Meaning of λ:** how fast the best value grows when the constraint is loosened (circle $x^2 + y^2 = c$ → max area $2c$ → slope 2 = λ). For the ensemble, $\beta$ will measure how fast $\ln\Omega$ grows when the energy is increased.

**General form:** $u = f - \sum_i \lambda_i g_i$ (Eq. 1.22); set $\partial u/\partial(\text{each variable}) = 0$ and $\partial u/\partial\lambda_i = 0$ (Eq. 1.23).

| Recipe | Circle | Ensemble |
|---|---|---|
| variables | $x, y$ | $n_1, n_2, \dots$ |
| maximise | $4xy$ | $\ln\Omega = \eta\ln\eta - \sum n_i\ln n_i$ |
| constraints | $x^2 + y^2 - 1$ | $\sum n_i - \eta$; $\sum n_i E_i - E_T$ |
| multipliers | $\lambda$ | $\alpha$, $\beta$ |

---

<a name="9"></a>

# 9. The Boltzmann distribution (Eqs. 1.24–1.29)

$$u = \eta\ln\eta - \sum_i n_i\ln n_i - \alpha\Big(\sum_i n_i - \eta\Big) - \beta\Big(\sum_i n_i E_i - E_T\Big) \qquad\text{(Eq. 1.24)}$$

> **Typo:** the notes print the last bracket as $(\sum_i E_i - E_T)$ — the $n_i$ is missing.

**Differentiate with respect to one $n_j$** (others fixed), term by term:

| Term | derivative w.r.t. $n_j$ |
|---|---|
| $\eta\ln\eta$ | 0 |
| $-\sum_i n_i\ln n_i$ | $-(\ln n_j + 1)$ (product rule: $\frac{d}{dn}(n\ln n) = \ln n + 1$) |
| $-\alpha(\sum n_i - \eta)$ | $-\alpha$ |
| $-\beta(\sum n_i E_i - E_T)$ | $-\beta E_j$ |

$$-\ln n_j - 1 - \alpha - \beta E_j = 0 \qquad\text{(Eq. 1.25)}$$

With $\alpha' = 1 + \alpha$: $\ln n_j = -\alpha' - \beta E_j$, so

$$n_j = e^{-\alpha'}\,e^{-\beta E_j} \qquad\text{(Eq. 1.26)}$$

$e^{-\alpha'}$ is common to all levels; $e^{-\beta E_j}$ makes the population **fall exponentially with energy**. Sum over levels and use Eq. 1.7:

$$e^{-\alpha'}\sum_j e^{-\beta E_j} = \eta \;\;\text{(1.27)} \quad\Longrightarrow\quad e^{-\alpha'} = \frac{\eta}{\sum_j e^{-\beta E_j}} \;\;\text{(1.28)}$$

$$\boxed{p_j = \frac{n_j}{\eta} = \frac{e^{-\beta E_j}}{\sum_j e^{-\beta E_j}}} \qquad\text{(Eq. 1.29, the key result)}$$

**Check against brute-force counting** (η = 50,000; levels 0, 1, 2): $p = 0.6819, 0.2363, 0.0819$. Ratios $p_2/p_1 = p_3/p_2 = 0.3465$ — exponential ✓, so $e^{-\beta} = 0.3465$, $\beta = 1.06$. Eq. 1.29 with β = 1.06 gives 0.6818, 0.2363, 0.0819 ✓. β is fixed by Eq. 1.8: $\sum E_j p_j = 0.400 = E_T/\eta$ ✓.

![Counting (bars) vs Eq. 1.29 (curve)](figures/fig10_boltzmann_vs_counting.png)

---

<a name="10"></a>

# 10. Average energy and the partition function (Eqs. 1.30–1.33)

$$\bar E = \sum_j E_j p_j = \frac1\eta\sum_j E_j n_j = \frac{E_T}{\eta} \;\;\text{(1.30)}, \qquad E_T = \eta\bar E \;\;\text{(1.31)}$$

$$\bar E = \frac{\sum_j E_j e^{-\beta E_j}}{\sum_j e^{-\beta E_j}} \qquad\text{(Eq. 1.32 — this equation fixes β for a given } \bar E\text{)}$$

| β (levels 0, 1, 2) | 0 | 0.5 | **1.06** | 2 | 5 |
|---|---|---|---|---|---|
| $\bar E$ | 1.000 | 0.680 | **0.400** | 0.149 | 0.007 |

Large β ↔ low energy ("cold"); small β ↔ high energy ("hot").

![Average energy vs β](figures/fig11_Ebar_vs_beta.png)

$$Q_{NVT} = \sum_j e^{-\beta E_j} \qquad\text{(Eq. 1.33, the partition function)}$$

- The normalisation factor: $p_j = e^{-\beta E_j}/Q$, $\bar E = \frac1Q\sum_j E_j e^{-\beta E_j}$, so $\sum_j E_j e^{-\beta E_j} = Q\bar E$.
- The sum is over **states** (equal-energy states each counted).
- $Q$ ≈ **number of states in use**: levels 0,1,2 give $Q = 3$ (β = 0), 1.467 (β = 1.06), 1.007 (β = 5).

**Two-state example** ($E = 0, 2$; β = 1): $Q = 1 + e^{-2} = 1.135$, $p = 0.881, 0.119$, $\bar E = 0.238$.

---

<a name="11"></a>

# 11. Particle in a box (§1.2.3, Eqs. 1.34–1.37)

$Q$ needs a list of energies. The first example: **one gas particle in a cubic box** of edge $L$ (each member holds $N = 1$ particle).

$$E_{n_x,n_y,n_z} = \frac{h^2}{8mL^2}\big(n_x^2 + n_y^2 + n_z^2\big), \qquad n_x, n_y, n_z = 1, 2, 3, \dots \qquad\text{(Eq. 1.34)}$$

- One **state** = one triple $(n_x, n_y, n_z)$; $(2,1,1)$, $(1,2,1)$, $(1,1,2)$ share an energy but are three states.
- Argon ($m = 6.63\times10^{-26}$ kg), $L = 1$ cm: $h^2/8mL^2 = 8.3\times10^{-39}$ J, about $5\times10^{17}$ times smaller than $kT$ at 300 K — levels are packed extremely close.
- *"Quantum mechanics is a zero temperature theory"*: levels depend only on $m$ and $L$; temperature enters only through β (how much each level is used).

**Full derivation of Eq. 1.36**

1. Write $a = \beta h^2/(8mL^2)$ (a pure number). $Q = \sum_{n_x}\sum_{n_y}\sum_{n_z} e^{-a(n_x^2 + n_y^2 + n_z^2)}$.
2. $e^{-a(n_x^2+n_y^2+n_z^2)} = e^{-an_x^2}e^{-an_y^2}e^{-an_z^2}$, so the triple sum factorises (multiplying out $(f_1 + f_2 + \cdots)^3$ gives every triple once):
$$Q = \Big(\sum_{n=1}^{\infty} e^{-an^2}\Big)^3 \qquad\text{(Eq. 1.35)}$$
3. $a \approx 2\times10^{-18}$, so terms change very slowly → sum ≈ integral: $\sum_{n\ge1} e^{-an^2} \approx \int_0^\infty e^{-an^2}dn$.
4. Gaussian integral (Eq. 1.37): $\int_{-\infty}^{\infty} e^{-ax^2}dx = \sqrt{\pi/a}$; from 0 to ∞ it is **half**, $\frac12\sqrt{\pi/a}$. *(The notes print Eq. 1.37 without $dx$ and with $\alpha$ for $a$.)*
   *Why √(π/a):* square it and use polar coordinates (Topic 1 §9): $I^2 = \int_0^{2\pi}\!d\phi\int_0^\infty e^{-ar^2}r\,dr = 2\pi\cdot\frac{1}{2a} = \pi/a$.
5. Substitute $a$: $\frac12\sqrt{\frac{8\pi mL^2}{\beta h^2}} = \sqrt{\frac{2\pi mL^2}{\beta h^2}} = L\left(\frac{2\pi m}{\beta h^2}\right)^{1/2}$.
6. Cube, with $L^3 = V$:

$$Q = \left(\frac{2\pi m}{\beta h^2}\right)^{3/2} V \qquad\text{(Eq. 1.36)}$$

![Sum (bars) vs Gaussian area (curve) for a = 0.01](figures/fig12_box_sum_vs_integral.png)

At $a = 0.01$ the sum is 8.36 and the area 8.86; the gap stays ≈ 0.5 while the total grows as $1/\sqrt a$ — negligible for a real particle (~$6\times10^8$ per direction).

$Q \propto V$, $\propto m^{3/2}$, $\propto \beta^{-3/2}$. Argon, 1 cm³, 300 K (using $\beta = 1/kT$ from §12): $Q = (6.3\times10^8)^3 = 2.5\times10^{26}$ states in use.

---

<a name="12"></a>

# 12. Finding β from the pressure (§1.2.4, Eqs. 1.38–1.42)

**Plan:** compute the pressure with the ensemble; it contains β; compare with the ideal gas law.

**Pressure of one state.** Squeezing the box slowly raises every level (quantum numbers unchanged); with no heat, work in = energy gained, $dE_j = -P_j\,dV$:

$$P_j = -\left(\frac{\partial E_j}{\partial V}\right)_N \qquad\text{(Eq. 1.38)}$$

![Every level rises by (1/0.8)² = 1.56 when the box edge shrinks to 0.8 L](figures/fig13_levels_rise_squeezed.png)

With $L^{-2} = V^{-2/3}$: $E_j = \frac{h^2R^2}{8m}V^{-2/3}$ → $\frac{\partial E_j}{\partial V} = -\frac23\frac{E_j}{V}$ → $\boxed{P_j = \frac23\frac{E_j}{V}}$.

**Average pressure** (Eq. 1.17 with Boltzmann $p_j$):

$$\bar P = \frac{-\sum_j (\partial E_j/\partial V)_N\,e^{-\beta E_j}}{Q} \qquad\text{(Eq. 1.39)}$$

Top $= \frac{2}{3V}\sum_j E_j e^{-\beta E_j} = \frac{2}{3V}Q\bar E$ (identity from §10), so $\bar P = \frac{2}{3V}\bar E$, i.e. $\bar P V = \frac23\bar E$.

**$\bar E$ from a shortcut.** $\frac{\partial Q}{\partial\beta} = \sum_j(-E_j)e^{-\beta E_j}$ (each $E_j$ is constant in β; $\frac{d}{d\beta}e^{-\beta E} = -Ee^{-\beta E}$), so

$$\frac{\partial\ln Q}{\partial\beta} = \frac1Q\frac{\partial Q}{\partial\beta} = -\bar E$$

For the box, $\ln Q = \frac32\ln\frac{2\pi m}{h^2} - \frac32\ln\beta + \ln V$ → $\bar E = \frac{3}{2\beta}$. *Check (two-state, β = 1):* $[\ln Q(1.01) - \ln Q(0.99)]/0.02 = -0.2384 = -\bar E$ ✓.

Top of Eq. 1.39 $= \frac{Q}{\beta V} = \frac1\beta\left(\frac{2\pi m}{\beta h^2}\right)^{3/2}$ (Eq. 1.40), hence

$$\bar P V = \frac1\beta \qquad\text{(Eq. 1.41)}$$

**Identify β.** For one particle the ideal gas law is $PV = kT$ ($k = R/N_A$). So

$$\boxed{\beta = \frac{1}{kT}} \qquad\text{(Eq. 1.42)}$$

> **Typo:** Eq. 1.42 prints "$\beta = kT$". It must be $1/kT$: it follows from $PV = 1/\beta = kT$, and β multiplies an energy in an exponent, so it must have units 1/energy.

At 300 K: $kT = 4.14\times10^{-21}$ J = 0.0259 eV; β = $2.41\times10^{20}$ J⁻¹. Also $\bar E = \frac32 kT$. One argon atom in 1 cm³ at 300 K: $\bar P = 4.14\times10^{-15}$ Pa $= kT/V$ ✓.

---

<a name="13"></a>

# 13. The thermal de Broglie wavelength; E and P from Q (Eqs. 1.43–1.48)

$$Q = \left(\frac{2\pi mkT}{h^2}\right)^{3/2}V \;\;\text{(1.43)}, \qquad \Lambda = \frac{h}{\sqrt{2\pi mkT}}, \quad Q = \frac{V}{\Lambda^3} \;\;\text{(1.44)}$$

## 13.1 What Λ is

1. **Particles behave like waves** with de Broglie wavelength $\lambda = h/p$. Heavy/fast → short; light/slow → long. Think of it as the particle's **fuzzy size**: it is a smeared-out wave packet, not a point. (Argon at 430 m/s: $\lambda = 0.23$ Å.)
2. **Thermal version:** temperature sets the typical momentum (~$\sqrt{mkT}$), giving $\Lambda = h/\sqrt{2\pi mkT}$ (the $2\pi$ comes from the Gaussian integral; argon at 300 K: $\Lambda = 0.16$ Å). **Λ = fuzzy size of a typical particle at temperature T.**
3. **$Q = V/\Lambda^3$ = number of cubes of side Λ that fit in the box** ≈ number of states the particle can use.

![Classical point vs quantum wave packet; width ≈ Λ](figures/fig14_wave_packet.png)

![The same box cut into Λ-cells: small Λ → many cells (large Q); large Λ → few cells](figures/fig15_lambda_cells.png)

| Particle | $\Lambda$ | why |
|---|---|---|
| argon, 300 K | 0.16 Å | reference |
| helium, 300 K | 0.50 Å | 10× lighter → $\sqrt{10}$ fuzzier |
| helium, 4 K | 4.4 Å | 75× colder → $\sqrt{75}$ fuzzier again |
| electron, 300 K | 43 Å | ~73,000× lighter than argon |

$\Lambda \propto 1/\sqrt m$, $\propto 1/\sqrt T$. **Why it matters:** Λ ≪ spacing → classical points; Λ ≈ spacing → wave packets overlap → quantum (liquid He, electrons in metals).

![Λ on a log scale vs typical spacings](figures/fig16_lambda_values.png)

![Probability clouds 3.5 Å apart: argon 300 K separate; helium 4 K and electrons overlap](figures/fig17_lambda_overlap.png)

## 13.2 E and P directly from Q

$\frac{\partial}{\partial T}e^{-E_j/kT} = \frac{E_j}{kT^2}e^{-E_j/kT}$, so

$$\left(\frac{\partial Q}{\partial T}\right)_{N,V} = \frac{1}{kT^2}\sum_j E_j e^{-E_j/kT} \;\;\text{(1.45)} \quad\Longrightarrow\quad \bar E = kT^2\left(\frac{\partial\ln Q}{\partial T}\right)_{N,V} \;\;\text{(1.46)}$$

(same as $\bar E = -\partial\ln Q/\partial\beta$, since $\partial/\partial T = -\frac{1}{kT^2}\partial/\partial\beta$).

$$\left(\frac{\partial Q}{\partial V}\right)_{N,T} = -\frac{1}{kT}\sum_j\frac{\partial E_j}{\partial V}e^{-E_j/kT} \;\;\text{(1.47)} \quad\Longrightarrow\quad \bar P = kT\left(\frac{\partial\ln Q}{\partial V}\right)_{N,T} \;\;\text{(1.48)}$$

Particle in a box: $\ln Q = \frac32\ln T + \ln V + \text{const}$ → $\bar E = \frac32 kT$, $\bar P = kT/V$ — in one line each. **Every property is a derivative of ln Q.**

---

<a name="14"></a>

# 14. Where entropy comes from

**Goal:** a thermodynamic potential. At fixed $N$, $V$, $T$ it is the Helmholtz energy $A = E - TS$, $dA = -S\,dT - P\,dV + \mu\,dN$. First we need $S$.

**Two ways the energy changes.** From $E = \sum_j E_j p_j$:

$$dE = \underbrace{\sum_j E_j\,dp_j}_{\text{heat: levels fixed, populations shift}} + \underbrace{\sum_j p_j\,dE_j}_{\text{work: populations fixed, levels shift}}$$

![Heat reshuffles populations; work moves levels](figures/fig18_heat_vs_work.png)

**Heat term.** From Eq. 1.29, $\ln p_j = -E_j/kT - \ln Q$, so $E_j = -kT(\ln p_j + \ln Q)$:

$$\sum_j E_j\,dp_j = -kT\sum_j\ln p_j\,dp_j - kT\ln Q\underbrace{\sum_j dp_j}_{=0} = -kT\,d\Big(\sum_j p_j\ln p_j\Big)$$

($\sum p_j = 1$ always, so $\sum dp_j = 0$; and $d(\sum p\ln p) = \sum\ln p\,dp + \sum dp$.) The notes drop the $-kT$ on the $\ln Q$ term — harmless, it vanishes.

**Work term.** $dE_j = -P_j\,dV$ → $\sum_j p_j\,dE_j = -P\,dV$.

**Compare** $dE = -kT\,d(\sum p\ln p) - P\,dV$ with $dE = T\,dS - P\,dV$:

$$\boxed{S = -k\sum_j p_j\ln p_j + C}$$

Entropy is set by **how spread out** the probabilities are: (1, 0) → 0; (0.9, 0.1) → 0.325 k; (0.5, 0.5) → ln 2 = 0.693 k (largest); (0.5, 0.25, 0.25) → 1.040 k. Heat changes populations (and $S$); reversible work only moves levels.

---

<a name="15"></a>

# 15. The Helmholtz free energy A = −kT ln Q (Eq. 1.49)

Insert $\ln p_j = -E_j/kT - \ln Q$:

$$S = k\sum_j p_j\Big(\frac{E_j}{kT} + \ln Q\Big) + C = \frac{E}{T} + k\ln Q + C$$

(first piece: $\frac1T\sum p_jE_j = E/T$; second: $\ln Q\sum p_j = \ln Q$). Then

$$A = E - TS = -kT\ln Q - TC$$

The notes set $C = 0$: only differences are measurable, and with $C = 0$ a system certainly in one state has $S = 0$ (third law).

$$\boxed{A = -kT\ln Q_{NVT}} \qquad\text{(Eq. 1.49)} \qquad\Longleftrightarrow\qquad Q = e^{-A/kT}$$

More accessible states → larger $Q$ → lower $A$. **Check** (two-state, energies in kT): $S/k = -\sum p\ln p = 0.3653 = E/kT + \ln Q = 0.2384 + 0.1269$ ✓; $A/kT = -\ln Q = -0.1269$ ✓. One argon atom, 1 cm³, 300 K: $\ln Q = 60.8$, $A = -2.5\times10^{-19}$ J.

![From energy levels to Q to A to every property](figures/fig19_chain_Q_A.png)

---

<a name="16"></a>

# 16. All thermodynamic properties from A (Eqs. 1.50–1.55)

$dA = dE - T\,dS - S\,dT$ with $dE = T\,dS - P\,dV + \mu\,dN$:

$$dA = -S\,dT - P\,dV + \mu\,dN \qquad\text{(Eq. 1.50)}$$

Turn one knob, hold the others:

$$P = -\Big(\frac{\partial A}{\partial V}\Big)_{T,N} = kT\Big(\frac{\partial\ln Q}{\partial V}\Big)_{T,N} \qquad\text{(1.51)}$$

$$S = -\Big(\frac{\partial A}{\partial T}\Big)_{V,N} = k\ln Q + kT\Big(\frac{\partial\ln Q}{\partial T}\Big)_{V,N} \qquad\text{(1.52; product rule — both } kT \text{ and } \ln Q \text{ depend on } T\text{)}$$

$$\mu = \Big(\frac{\partial A}{\partial N}\Big)_{V,T} = -kT\Big(\frac{\partial\ln Q}{\partial N}\Big)_{V,T} \qquad\text{(1.53; needs } Q \text{ for } N \text{ particles, §23)}$$

$$E = A + TS = kT^2\Big(\frac{\partial\ln Q}{\partial T}\Big)_{V,N} \qquad\text{(1.54)}$$

**One particle in a box** ($\ln Q = \ln V + \frac32\ln T + \text{const}$):

$$P = \frac{kT}{V}, \qquad E = \frac32 kT, \qquad S = \frac32 k + k\ln\frac{V}{\Lambda^3} \qquad\text{(Eq. 1.55)}$$

These are classical results because the sum over quantum levels was replaced by an integral (a continuum). Argon, 1 cm³, 300 K: $S = 62.27\,k = 8.60\times10^{-22}$ J/K; $E - TS = -2.517\times10^{-19}$ J $= A$ ✓.

---

<a name="17"></a>

# 17. N particles: the distinguishable case (§1.3, Eqs. 1.56–1.58)

From now on **$q$** = partition function of **one** particle; **$Q$** = of the whole $N$-particle system.

- **Identical but distinguishable:** copper atoms — identical, but each sits on its own lattice site, so it can be labelled by position.
- **Identical and indistinguishable:** N₂ gas — molecules move and swap; nothing labels them (§19).

**Two particles a, b, two levels each** (Fig. 1.4), non-interacting so energies add. The 4 states are $(a1,b2)$, $(a2,b1)$, $(a1,b1)$, $(a2,b2)$, and

$$Q = \big(e^{-\beta\epsilon_{a1}} + e^{-\beta\epsilon_{a2}}\big)\big(e^{-\beta\epsilon_{b1}} + e^{-\beta\epsilon_{b2}}\big) = q_a q_b = q^2 \qquad\text{(Eq. 1.56)}$$

Multiplying out the brackets lists each combined state once.

**Binary alloy** (Fig. 1.5): a with 2 levels, b with 3 → 6 states, $Q = q_a q_b$ (Eqs. 1.57–1.58). With a-levels 0, 1 and b-levels 0, 1, 2 (units of kT):

![Each of the 6 pair states has factor = row factor × column factor; total 2.056 = 1.368 × 1.503](figures/fig20_two_particle_grid.png)

General: $Q = q^N$ (identical, distinguishable); $Q = q_a^{N_a}q_b^{N_b}$ (mixture). **Conditions:** energies add (no or weak interactions) and particles are distinguishable. **Consequence:** $\ln Q = N\ln q$, so $A$, $E$, $S$ are proportional to $N$ (extensive). Example: $q = 1.368$, $N = 1000$ → $\ln Q = 313.3$.

---

<a name="18"></a>

# 18. Why energies add; q = q_tr q_rot q_vib (Eqs. 1.59–1.62)

**Quantum vocabulary.** Hamiltonian $H$ = the total-energy expression; Schrödinger equation $H\psi = E\psi$: an allowed state is a wavefunction that $H$ returns multiplied by a number, its energy $E$.

**Two non-interacting particles:** $H = H_a + H_b$ (no cross term). Try $\psi = \psi_a\psi_b$: $H_a$ acts only on a, treating $\psi_b$ as a constant, so $H_a(\psi_a\psi_b) = E_a\psi_a\psi_b$; likewise for b. Hence

$$H\psi = (E_a + E_b)\psi$$

Wavefunctions multiply → energies add → partition functions multiply → **$\ln Q$ adds** → $A$, $S$, $E$ add (*"this additive property arises from the logarithm"*).

$$E = kT^2\frac{\partial\ln q_a}{\partial T} + kT^2\frac{\partial\ln q_b}{\partial T} = E_a + E_b \qquad\text{(Eqs. 1.59–1.60)}$$

Single level each: $q_a = e^{-E_a/kT}$ → $kT^2\cdot E_a/(kT^2) = E_a$ ✓. Two levels each (Eqs. 1.61–1.62): total = sum of each particle's **mean** energy. Check (alloy): $\bar E_a = 0.269$, $\bar E_b = 0.425$, sum 0.694 = direct average over 6 states ✓.

**Inside one molecule** — uncoupled (or weakly coupled) motions:

$$H = H_{tr} + H_{rot} + H_{vib} \;\Longrightarrow\; q = q_{tr}\,q_{rot}\,q_{vib}, \qquad E = E_{tr} + E_{rot} + E_{vib}$$

![Translation, rotation and vibration of a diatomic molecule](figures/fig21_molecule_motions.png)

($q_{tr}$ = particle in a box, §11; $q_{vib}$ = oscillator, §21; $q_{rot}$ = rigid rotor, §24. "Weakly coupled" ignores small effects such as a spinning bond stretching.)

---

<a name="19"></a>

# 19. Indistinguishable particles and the N! (Eqs. 1.63–1.65)

For identical **indistinguishable** particles, "a in level 1, b in level 2" and "a in level 2, b in level 1" are the **same** state — but $q^N$ counts it twice.

**Boltzmann statistics (high-temperature limit):** far more levels than particles, so two particles (almost) never occupy the same level; those cases are dropped. (Argon, 1 cm³, 1 bar: ~$2.5\times10^{26}$ states per particle vs ~$2.4\times10^{19}$ particles.) The notes also name Fermi–Dirac statistics — exact quantum counting, not needed in this limit.

**Two identical particles, two levels** (Fig. 1.6): label them $a$, $a'$, expand $q\,q'$ into 4 terms, drop the same-level ones:

$$Q \to e^{-\beta(\epsilon_1+\epsilon_2')} + e^{-\beta(\epsilon_2+\epsilon_1')} = 2e^{-\beta E_1} \;\;\text{(1.63)} \quad\Longrightarrow\quad Q = \frac{q^2}{2} \;\;\text{(1.64)}$$

![q² lists 4 labelled terms; the two mixed ones are one real state](figures/fig22_q2_overcount.png)

**Three particles, three levels** (Fig. 1.7): 27 labelled arrangements; distinct ones = **10** (3 all-in-one-level + 6 two-and-one + 1 one-per-level; 3×1 + 6×3 + 1×6 = 27). *The notes say 15 — a slip.* Only "one per level" survives; $q^3$ counts it $3! = 6$ times → $Q = q^3/3!$.

$$\boxed{Q_{NVT} = \frac{q^N}{N!}} \qquad\text{(Eq. 1.65)}$$

> *It is important to note that the $N!$ correction is valid when only one particle can occupy the same energy level.*

Crystal (distinguishable): $q^N$. Gas (indistinguishable): $q^N/N!$.

---

<a name="20"></a>

# 20. When is the N! valid? (Eqs. 1.66–1.69)

Need: **reachable states ≫ N**. Count states below energy ε:

$$\epsilon = \frac{h^2}{8mL^2}R^2, \quad R^2 = n_x^2 + n_y^2 + n_z^2 \;\;\text{(1.66)}, \qquad R^2 = \frac{8mL^2\epsilon}{h^2} \;\;\text{(1.67)}$$

Each state is a grid point; energy ∝ (distance from origin)². States with energy ≤ ε are the points inside a sphere of radius $R$, **positive octant only**, each owning unit volume:

![69 grid points inside a quarter circle of R = 10 vs area 78.5](figures/fig23_state_counting.png)

$$g(\epsilon) = \frac18\cdot\frac{4\pi R^3}{3} = \frac{4\pi}{3}\left(\frac{2mL^2\epsilon}{h^2}\right)^{3/2}$$

With $\epsilon = \frac32 kT$, require $g \gg N$:

$$\frac{4\pi}{3}\left(\frac{3mL^2kT}{h^2}\right)^{3/2} \gg N \qquad\text{(Eq. 1.68)}$$

Using $L^3 = V$ and $(mkT/h^2)^{3/2} = 1/[(2\pi)^{3/2}\Lambda^3]$: $g = 1.38\,V/\Lambda^3$ (≈ $q$). Dropping the factor ~1:

$$\boxed{\frac{N}{V}\Lambda^3 \ll 1} \qquad\text{(Eq. 1.69)}$$

= the fraction of the box filled by the particles' Λ-cells must be tiny (equivalently Λ ≪ spacing).

| System | $N/V$ (m⁻³) | Λ | $N\Lambda^3/V$ | verdict |
|---|---|---|---|---|
| argon gas, 1 bar, 300 K | $2.4\times10^{25}$ | 0.16 Å | $1\times10^{-7}$ | classical ✓ |
| liquid argon, 87 K | $2.1\times10^{28}$ | 0.30 Å | $5\times10^{-4}$ | classical ✓ |
| liquid helium, 4.2 K | $1.9\times10^{28}$ | 4.3 Å | 1.5 | quantum ✗ |
| electrons in copper, 300 K | $8.5\times10^{28}$ | 43 Å | 6,800 | strongly quantum ✗ |

---

<a name="21"></a>

# 21. The Einstein crystal (§1.4.1, Eqs. 1.70–1.71)

**Einstein's model:** each atom vibrates independently about its lattice site with one frequency ν, in 3 directions → $3N$ independent, distinguishable oscillators: $Q = q_{vib}^{3N}$.

**Levels:** $\epsilon_n = (n + \frac12)h\nu$, $n = 0, 1, 2, \dots$ — equally spaced by $h\nu$; lowest is $\frac12 h\nu$ (**zero-point energy**).

![Equally spaced levels in a parabolic well](figures/fig24_oscillator_levels.png)

**Exact sum.** Pull out $e^{-h\nu/2kT}$; the rest is a geometric series in $x = e^{-h\nu/kT}$: $1 + x + x^2 + \cdots = 1/(1-x)$ (since $S - xS = 1$):

$$q_{vib} = \frac{e^{-h\nu/2kT}}{1 - e^{-h\nu/kT}} = \frac{e^{-\Theta/2T}}{1 - e^{-\Theta/T}}, \qquad \Theta = \frac{h\nu}{k} \qquad\text{(Eq. 1.70)}$$

> **Typo:** the notes print $1 - e^{-\Theta/kT}$; it is $1 - e^{-\Theta/T}$.

Θ = temperature at which $kT$ equals the spacing $h\nu$. $T \ll \Theta$: vibration frozen; $T \gg \Theta$: many levels used. No integral needed — the sum is exact.

**High-T limit.** With $u = \Theta/T$ small: top ≈ $1 - u/2$, bottom $1 - e^{-u} = u - u^2/2 = u(1 - u/2)$, so

$$q_{vib} \approx \frac{T}{\Theta} = \frac{kT}{h\nu} \qquad\text{(Eq. 1.71)}$$

> The notes keep only first-order terms and write $T/\Theta - \frac12$; expanding top and bottom consistently, the $(1 - u/2)$ cancels and the "$-\frac12$" disappears. Their final $kT/h\nu$ is right.

| $T/\Theta$ | 0.1 | 0.5 | 1 | 2 | 10 |
|---|---|---|---|---|---|
| exact $q_{vib}$ | 0.0067 | 0.43 | 0.96 | 1.98 | 9.996 |
| $T/\Theta$ | 0.1 | 0.5 | 1 | 2 | 10 |

$kT/h\nu$ ≈ (thermal energy)/(spacing) ≈ number of reachable levels. **Payoff (high T):** $\ln Q = 3N\ln(T/\Theta)$ → $E = 3NkT$ → $C_V = 3Nk = 3R$ per mole = 24.9 J/(mol·K) (**Dulong–Petit**). Below Θ vibrations freeze (diamond, Θ ≈ 1300 K, has a low room-temperature heat capacity). Einstein neglects coupling between neighbouring atoms.

---

<a name="22"></a>

# 22. Gas adsorption on a surface

**Model:** $M$ identical sites, $N$ molecules, at most one per site, each with binding energy $\epsilon_s$; no interactions; other motions ignored.

- One molecule on a site: one level → $q_{site} = e^{-\epsilon_s/kT}$.
- Every arrangement has energy $N\epsilon_s$; arrangements = choices of which $N$ of $M$ sites are filled (Eq. 1.4):

$$Q_{NMT} = \Omega\,q_{site}^N = \frac{M!}{N!\,(M-N)!}\,e^{-N\epsilon_s/kT}$$

> **Typo:** the notes print $(M - N)$; it is $(M - N)!$. $\Omega$ = degeneracy (states sharing the energy $N\epsilon_s$); $M$ replaces $V$.

![Two of the 560 arrangements of 3 molecules on 16 sites](figures/fig25_adsorption.png)

**Sparse limit** $M \gg N$: $M!/(M-N)! \approx M^N$ → $Q \approx (Mq_{site})^N/N!$, the familiar $q^N/N!$ with $q = Mq_{site}$ (M = 1000, N = 3: exact 166,167,000 vs 166,666,667).

**Thermodynamics:** $E = N\epsilon_s$ (ln Ω has no T); $S = k\ln\Omega$ (all entropy from arrangements — Boltzmann's formula, which returns in the NVE ensemble, §1.6.2); $A = N\epsilon_s - kT\ln\Omega$. With Stirling and coverage $\theta = N/M$:

$$\frac{S}{Mk} = -\big[\theta\ln\theta + (1-\theta)\ln(1-\theta)\big] \qquad (\theta = 0.1: 0.325;\; 0.25: 0.562;\; 0.5: 0.693 \text{ max})$$

With the μVT ensemble this model gives the Langmuir isotherm.

---

<a name="23"></a>

# 23. The ideal gas (§1.4.2, Eqs. 1.72–1.75)

$$Q_{NVT} = \frac{1}{N!}\left(\frac{V}{\Lambda^3}\right)^N \qquad\text{(Eq. 1.72)}$$

> **Typo:** the notes print the exponent as $3N$. One atom's $V/\Lambda^3$ already contains all three directions, so it is $N$.

$$\ln Q \approx N\ln\frac{V}{\Lambda^3} - N\ln N + N = N\ln\frac{V}{N\Lambda^3} + N, \qquad \frac{\partial\ln Q}{\partial V} = \frac NV, \;\; \frac{\partial\ln Q}{\partial T} = \frac{3N}{2T}$$

$$P = \frac{NkT}{V}, \qquad E = \frac32 NkT, \qquad S = Nk\left[\ln\frac{V}{N\Lambda^3} + \frac52\right] \qquad\text{(Eq. 1.73)}$$

> **Typo:** the notes write $S = \frac32 Nk + k[\ln\frac{V}{\Lambda^3} - N\ln N + N]$; the first log needs a factor $N$.

**Sackur–Tetrode check, argon at 1 bar, 298.15 K:** $V/N = kT/P = 4.12\times10^{-26}$ m³, $\Lambda = 0.160$ Å, $V/N\Lambda^3 = 1.006\times10^7$, $\ln = 16.12$, $S/n = R(16.12 + 2.5) = $ **154.8 J/(mol·K)** — the measured value is 154.8.

**Why the N! matters (Gibbs paradox):** removing a wall between two identical boxes of the same gas changes nothing physical. With $N!$, $S$ depends on $V/N$ (unchanged) → ΔS = 0 ✓. Without it, $S \ni N\ln V$ → spurious ΔS = 2Nk ln 2.

![Removing the wall: ΔS = 0 with N!, 2Nk ln 2 without](figures/fig26_gibbs_paradox.png)

**Chemical potential.** $\frac{\partial}{\partial N}[N\ln\frac{V}{\Lambda^3} - N\ln N + N] = \ln\frac{V}{N\Lambda^3}$, so

$$\mu = kT\ln\frac{N\Lambda^3}{V} = kT\Big(\ln\frac NV + \ln\Lambda^3\Big) = \underbrace{kT\ln\frac{\Lambda^3}{kT}}_{\mu^0(T)} + kT\ln P \qquad\text{(Eqs. 1.74–1.75)}$$

Statistical mechanics supplies $\mu^0(T)$. Each log alone has units; in practice measure $P$ against $P^\circ$ = 1 bar: $\mu = kT\ln\frac{P^\circ\Lambda^3}{kT} + kT\ln\frac{P}{P^\circ}$. Argon, 1 bar, 298 K: $\mu = -16.12\,kT \approx -40.0$ kJ/mol. Very negative $\mu/kT$ ⇔ Boltzmann limit.

---

<a name="24"></a>

# 24. The rigid rotor

Two atoms on a rigid bond of length $l$: moment of inertia $I = \mu l^2$, reduced mass $\mu = m_1m_2/(m_1 + m_2)$. (N₂: μ = 7.0 u, l = 1.098 Å → $I = 1.40\times10^{-46}$ kg·m².)

$$\epsilon_J = \frac{J(J+1)h^2}{8\pi^2 I} = J(J+1)\,k\Theta_r, \qquad \Theta_r = \frac{h^2}{8\pi^2 Ik}, \qquad \omega_J = 2J + 1$$

Level $J$ holds $2J + 1$ states (axis orientations), each counted in $Q$.

![Rotor levels 0, 2, 6, 12, 20 kΘ_r with 1, 3, 5, 7, 9 states](figures/fig27_rotor_levels.png)

$$q_{rot} = \sum_{J=0}^\infty (2J+1)\,e^{-J(J+1)\Theta_r/T}$$

High T ($T \gg \Theta_r$): sum → integral; substitute $u = J(J+1)$, $du = (2J+1)dJ$:

$$q_{rot} = \int_0^\infty e^{-u\Theta_r/T}\,du = \frac{T}{\Theta_r} = \frac{8\pi^2 IkT}{h^2}$$

| Molecule | $\Theta_r$ | $T/\Theta_r$ at 300 K | exact sum |
|---|---|---|---|
| N₂ | 2.87 K | 104.4 | 104.8 |
| HCl | 15.2 K | 19.7 | 20.0 |
| H₂ | 87.6 K | 3.4 | 3.8 |

**Cautions on the notes' $Q = q_{rot}^N = \frac{1}{N!}(\frac{8\pi^2IkT}{h^2})^N$:** the $N!$ belongs once to the whole molecule, $Q = (q_{tr}q_{rot}q_{vib})^N/N!$; and homonuclear molecules need a **symmetry number**, $q_{rot} = T/(\sigma\Theta_r)$, $\sigma = 2$ for N₂, O₂; 1 for HCl (introduced in Eq. 1.83).

**Energy:** $E_{rot} = kT$ per molecule (2 rotational degrees of freedom). N₂ at 300 K: $\frac32 kT + kT$ + frozen vibration (Θ_vib ≈ 3400 K) → $C_V = \frac52 R = 20.8$ J/(mol·K), as measured.

---

<a name="25"></a>

# 25. Phase-space integrals (§1.5, Eqs. 1.76–1.83)

**Why:** real fluids have interactions $U(\mathbf r_1 \dots \mathbf r_N)$ with no listable quantum levels. The classical form uses the Hamiltonian of Topic 1 and *"allows us to include interactions in a convenient manner."*

$$H(\mathbf p,\mathbf q) = \frac{1}{2m}\sum_{i=1}^{N}(p_{xi}^2 + p_{yi}^2 + p_{zi}^2) + U(\mathbf r_1, \dots, \mathbf r_N) \qquad\text{(Eq. 1.77)}$$

$$\sum_j e^{-\beta E_j} \;\longrightarrow\; \int\!\cdots\!\int e^{-\beta H(\mathbf p,\mathbf q)}\,d\mathbf p\,d\mathbf q$$

**One particle in a box** ($U = 0$): positions give $V$; each momentum is a full Gaussian, $\int_{-\infty}^\infty e^{-p^2/2mkT}dp = \sqrt{2\pi mkT}$ (momentum can be negative — no factor ½):

$$q_{class} = V(2\pi mkT)^{3/2} \qquad\text{(Eq. 1.79)}$$

This **misses $h^3$** and **has units** (J·s)³. Divide by $h$ per position–momentum pair:

$$q_{class} = \frac{1}{h^3}\int e^{-\beta H}\,dp_x\,dp_y\,dp_z\,dx\,dy\,dz = \frac{V}{\Lambda^3} \qquad\text{(Eqs. 1.80–1.81)}$$

Each quantum state occupies ≈ $h$ of phase space per pair (Topic 1 §9.4), so volume/$h^3$ = number of states. Argon, 1 cm³, 300 K: $7.16\times10^{-74}/2.91\times10^{-100} = 2.46\times10^{26}$ ✓.

![x–p phase space cut into cells of area h, shaded by Boltzmann weight](figures/fig28_phase_space_cells.png)

$$Q_{NVT} = \frac{1}{N!\,h^{3N}}\int\!\cdots\!\int e^{-\beta H}\,d\mathbf p^{3N}\,d\mathbf q^{3N} \qquad\text{(Eq. 1.82)}$$

**Interactions:** kinetic depends only on momenta, $U$ only on positions, so always

$$Q = \frac{Z_N}{N!\,\Lambda^{3N}}, \qquad Z_N = \int e^{-\beta U}\,d\mathbf r_1\cdots d\mathbf r_N \;\;\text{(configurational integral)}$$

$U = 0$ → $Z_N = V^N$ → ideal gas ✓. $Z_N$ is what MD/MC sample and what RDFs and the van der Waals equation build on.

**General molecules** with $s$ degrees of freedom:

$$Q_{NVT} = \frac{1}{\sigma\,N!\,h^{sN}}\int e^{-\beta H}\,d\mathbf p^{sN}\,d\mathbf q^{sN} \qquad\text{(Eq. 1.83)}$$

| Molecule | $s$ | coordinates | σ |
|---|---|---|---|
| monatomic | 3 | $x, y, z$ | 1 |
| rigid homonuclear diatomic | 5 | $X, Y, Z, \theta, \phi$ | 2 |
| rigid heteronuclear diatomic | 5 | same | 1 |

> **Typo:** for the rigid diatomic the notes write $d\mathbf q^{3N}$; it is $d\mathbf q^{5N}$. (Strictly σ appears once per molecule, $\sigma^N$.)

*"The Jacobian of transformation … is unity"* — phase-space volume is the same in any coordinates when each is paired with its conjugate momentum (Topic 1 §9.2), so angles can be used freely.

---

<a name="26"></a>

# 26. The harmonic oscillator from phase space (Eqs. 1.84–1.85)

$$H = \frac{p^2}{2\mu} + \frac{k_s x^2}{2}, \qquad \nu = \frac{1}{2\pi}\sqrt{\frac{k_s}{\mu}} \qquad\text{(Eq. 1.84)}$$

($\mu$ = reduced mass, $k_s$ = spring constant.) Constant-$H$ curves are ellipses (Topic 1 §6); the ring between energies $nh\nu$ and $(n+1)h\nu$ has area $h$ = one state.

![Oscillator phase space: equal-area rings of area h](figures/fig29_oscillator_rings.png)

$$q_{vib} = \frac1h\int e^{-p^2/2\mu kT}dp\int e^{-k_sx^2/2kT}dx = \frac1h\sqrt{2\pi\mu kT}\sqrt{\frac{2\pi kT}{k_s}} = \frac{2\pi kT}{h}\sqrt{\frac{\mu}{k_s}} = \frac{kT}{h\nu}$$

The spring confines $x$ (no box needed). This equals the quantum high-T limit (Eq. 1.71): excellent for $kT \gg h\nu$ (T/Θ = 10: 9.996 vs 10), wrong at low T (T/Θ = 0.1: 0.0067 vs 0.1 — misses the frozen ground state and zero-point energy). **Rule:** the classical formula needs level spacing ≪ kT (and, for identical particles, $N\Lambda^3/V \ll 1$).

$$Q_{NVT} = q_{vib}^{3N} = \left(\frac{kT}{h\nu}\right)^{3N} \qquad\text{(Eq. 1.85; distinguishable sites, no } N!\text{)}$$

---

<a name="27"></a>

# 27. Summary, typos, common slips and practice problems

## 27.1 The chain of results

```
count arrangements of members          Ω(n) = η!/Π nᵢ!                    (1.9)
        │  n* dominates, Stirling, Lagrange (Σnᵢ = η, Σnᵢ Eᵢ = E_T)
        ▼
Boltzmann distribution                 pⱼ = e^{-βEⱼ}/Q,  Q = Σ e^{-βEⱼ}   (1.29, 1.33)
        │  particle in a box: P̄V = 1/β = NkT
        ▼
β = 1/kT                               Q = V/Λ³,  Λ = h/√(2πmkT)          (1.42, 1.44)
        │  dE = heat + work,  S = −k Σ p ln p
        ▼
A = −kT ln Q                           dA = −S dT − P dV + μ dN           (1.49–1.54)
        │  energies add → Q multiplies
        ▼
N particles                            Q = qᴺ (crystal),  qᴺ/N! (gas)     (1.56–1.65)
        │
        ▼
models: Einstein crystal, adsorption, ideal gas, rigid rotor
        │  sum over states → phase-space integral / hˢᴺ
        ▼
Q = Z_N/(N! Λ³ᴺ),  Z_N = ∫ e^{-βU} dr₁…dr_N                           (1.76–1.85)
```

## 27.2 Master formula table

| Quantity | Formula | Eq. |
|---|---|---|
| ways to arrange η members | $\Omega = \eta!/\prod n_i!$ | 1.9 |
| Stirling | $\ln N! \approx N\ln N - N$ | §7 (→ 1.20) |
| probability of state j | $p_j = e^{-\beta E_j}/Q$ | 1.29 |
| canonical partition function | $Q = \sum_j e^{-\beta E_j}$ | 1.33 |
| mean energy | $\bar E = -\partial\ln Q/\partial\beta = kT^2\,\partial\ln Q/\partial T$ | 1.32, §12, 1.46 |
| β | $\beta = 1/kT$ | 1.42 |
| thermal wavelength | $\Lambda = h/\sqrt{2\pi mkT}$ | 1.44 |
| one particle in a box | $q = V/\Lambda^3$ | 1.43–1.44 |
| pressure | $P = kT\,\partial\ln Q/\partial V$ | 1.48, 1.51 |
| entropy | $S = -k\sum_j p_j\ln p_j = \bar E/T + k\ln Q$ | §14, 1.52 |
| Helmholtz energy | $A = -kT\ln Q$, $dA = -S\,dT - P\,dV + \mu\,dN$ | 1.49–1.50 |
| chemical potential | $\mu = -kT\,\partial\ln Q/\partial N$ | 1.53 |
| distinguishable / indistinguishable | $Q = q^N$ / $Q = q^N/N!$ | 1.56, 1.65 |
| validity of $N!$ | $N\Lambda^3/V \ll 1$ | 1.69 |
| Einstein oscillator | $q_{vib} = e^{-\Theta/2T}/(1 - e^{-\Theta/T})$, high T: $T/\Theta$ | 1.70–1.71 |
| lattice adsorption | $Q = \frac{M!}{N!(M-N)!}e^{-N\epsilon_s/kT}$ | — |
| ideal gas | $Q = (V/\Lambda^3)^N/N!$, $S = Nk[\ln(V/N\Lambda^3) + 5/2]$ | 1.72–1.73 |
| ideal-gas μ | $\mu = kT\ln(N\Lambda^3/V) = \mu^0(T) + kT\ln P$ | 1.74–1.75 |
| rigid rotor | $q_{rot} = T/(\sigma\Theta_r)$, $\Theta_r = h^2/(8\pi^2Ik)$ | — |
| classical Q | $Q = \frac{1}{\sigma N!h^{sN}}\int e^{-\beta H}d\mathbf p\,d\mathbf q$ | 1.82–1.83 |
| classical oscillator | $q = kT/h\nu$ | 1.84 |

## 27.3 Typos and corrections in the notes

| Where | Printed | Correct |
|---|---|---|
| Fig. 1.1 text | 15 arrangements | 30 |
| mean of $p_G$ | $n_W$ | $\bar n_G$ |
| Eq. 1.10 example | — | needs $E_2 = E_1$ to satisfy the energy constraint |
| Eq. 1.16 | $\sum_i$ | $\sum_j$ |
| Eq. 1.24 | $n_i$ missing | $\sum n_i E_i$ |
| Stirling text | "$N!$ ≈" | "$\ln N!$ ≈" |
| Eq. 1.37 | no $dx$; $\alpha$ | $dx$ present; $a$ |
| Eq. 1.42 | $\beta = kT$ | $\beta = 1/kT$ |
| Eq. 1.70 | $1 - e^{-\Theta/kT}$ | $1 - e^{-\Theta/T}$ |
| Eq. 1.71 | $T/\Theta - \frac12$ | $T/\Theta$ (consistent expansion) |
| Fig. 1.7 text | 15 combinations | 10 |
| adsorption Q | $(M - N)$ | $(M - N)!$ |
| Eq. 1.72 | exponent $3N$ | $N$ |
| Eq. 1.73 | $k\ln(V/\Lambda^3)$ | $Nk\ln(V/\Lambda^3)$ |
| rotor Q | $N!$ inside $q_{rot}^N$, no σ | one $N!$ per molecule set; $q_{rot} = T/\sigma\Theta_r$ |
| §1.5, rigid diatomic | $d\mathbf q^{3N}$ | $d\mathbf q^{5N}$ |
| Eq. 1.83 | $\sigma N!$ | strictly $\sigma^N N!$ |

## 27.4 Common slips

1. **Probability = favourable ways ÷ Ω (all ways).** Not ÷ some partial count — that gives a conditional probability.
2. **$n_i$ counts ensemble members in state i, not particles.** Every member has the same N, V, T.
3. **T in Eq. 1.6 is observation time**, not temperature.
4. **Check both constraints** ($\sum n_i = \eta$, $\sum n_iE_i = E_T$) before computing Ω for a distribution.
5. **β = 1/kT**, units J⁻¹; it is not kT.
6. **Product rule gives the "−1"** when differentiating $n\ln n$: $\ln n + 1$.
7. **Λ ∝ 1/√T and 1/√m**; Q ∝ 1/Λ³, so doubling Λ divides Q by 8.
8. **Ideal-gas exponent is N, not 3N** — $V/\Lambda^3$ already covers three directions.
9. **$N!$ for gases, not for crystals** (lattice sites label the atoms).
10. **Rotor degeneracy 2J + 1** must multiply each Boltzmann factor.
11. **Symmetry number σ = 2** for homonuclear diatomics (N₂, O₂).
12. **Classical formulas need spacing ≪ kT** and, for identical particles, $N\Lambda^3/V \ll 1$.
13. **Gaussian momentum integrals run from −∞ to ∞** — no factor ½.
14. **Divide phase-space integrals by $h$ per coordinate–momentum pair**, or Q has units and is wrong in size.

## 27.5 Practice problems

**P1.** Six balls: 3 red, 2 blue, 1 green, in a row. How many distinct arrangements? What fraction of the balls is blue?
<details><summary>Answer</summary>

$6!/(3!\,2!\,1!) = 720/12 = 60$. Fraction blue = 2/6 = 1/3.
</details>

**P2.** How many ways to put 2 identical marbles in 6 boxes (one per box)? In 10 boxes?
<details><summary>Answer</summary>

$\binom62 = 15$; $\binom{10}{2} = 45$.
</details>

**P3.** A system has states with probabilities (0.5, 0.25, 0.25). Find $S/k$.
<details><summary>Answer</summary>

$S/k = -[0.5\ln0.5 + 2(0.25\ln0.25)] = 0.347 + 0.693 = 1.040$.
</details>

**P4.** Two levels, energies 0 and $kT$. Find Q and the probability of the upper level.
<details><summary>Answer</summary>

$Q = 1 + e^{-1} = 1.368$; $p_2 = e^{-1}/1.368 = 0.269$.
</details>

**P5.** For argon Λ = 0.160 Å at 300 K. Find Λ at 1200 K. How does $q = V/\Lambda^3$ change if Λ doubles?
<details><summary>Answer</summary>

$\Lambda \propto 1/\sqrt T$: $0.160/\sqrt4 = 0.080$ Å. If Λ doubles, Λ³ grows 8×, so q falls 8×.
</details>

**P6.** Is $Q = q^N/N!$ valid for argon gas at 1 bar and 300 K (Λ = 0.160 Å)?
<details><summary>Answer</summary>

$N/V = P/kT = 2.41\times10^{25}$ m⁻³; $N\Lambda^3/V = 2.41\times10^{25} \times (1.60\times10^{-11})^3 \approx 1\times10^{-7} \ll 1$. Yes.
</details>

**P7.** An Einstein oscillator has $e^{-\Theta/T} = 1/2$. Find $q_{vib}$.
<details><summary>Answer</summary>

$q = e^{-\Theta/2T}/(1 - e^{-\Theta/T}) = (1/\sqrt2)/(1/2) = \sqrt2 = 1.414$.
</details>

**P8.** What is the molar heat capacity of an Einstein crystal at $T \gg \Theta$?
<details><summary>Answer</summary>

$E = 3NkT$ → $C_V = 3R = 24.9$ J/(mol·K) (Dulong–Petit).
</details>

**P9.** 2 molecules adsorb on 4 sites. How many arrangements? What is $S/k$?
<details><summary>Answer</summary>

$\Omega = 4!/(2!\,2!) = 6$; $S/k = \ln6 = 1.79$.
</details>

**P10.** An ideal gas doubles its volume at constant T and N. Find ΔS.
<details><summary>Answer</summary>

$S = Nk[\ln(V/N\Lambda^3) + 5/2]$ → $\Delta S = Nk\ln2$.
</details>

**P11.** The pressure of an ideal gas rises tenfold at constant T. Find Δμ.
<details><summary>Answer</summary>

$\mu = \mu^0 + kT\ln P$ → $\Delta\mu = kT\ln10 = 2.303\,kT$.
</details>

**P12.** HCl has Θ_r = 15.2 K. Find $q_{rot}$ at 600 K. N₂ has Θ_r = 2.87 K; find $q_{rot}$ at 300 K including σ.
<details><summary>Answer</summary>

HCl (σ = 1): $600/15.2 = 39.5$. N₂ (σ = 2): $300/(2 \times 2.87) = 52.3$.
</details>

**P13.** A vibration has ν = 6×10¹² Hz. At 300 K, is the classical result $q = kT/h\nu$ reliable?
<details><summary>Answer</summary>

$kT = 4.14\times10^{-21}$ J, $h\nu = 3.98\times10^{-21}$ J → $kT/h\nu = 1.04$. The exact quantum value is 1.003. Since $kT$ is not ≫ $h\nu$, the classical formula is not reliable here (it happens to be close, but only a few levels are used, so the high-T assumption fails).
</details>

**P14.** Why is there no $N!$ in Eq. 1.85 for the crystal?
<details><summary>Answer</summary>

Each oscillator sits on its own lattice site, so the particles are distinguishable; swapping two atoms gives a different, countable state.
</details>

**P15.** Show that $\bar E = -\partial\ln Q/\partial\beta$ for $Q = \sum_j e^{-\beta E_j}$.
<details><summary>Answer</summary>

$\dfrac{\partial\ln Q}{\partial\beta} = \dfrac{1}{Q}\dfrac{\partial Q}{\partial\beta} = \dfrac{1}{Q}\sum_j(-E_j)e^{-\beta E_j} = -\sum_j E_jp_j = -\bar E$.
</details>
