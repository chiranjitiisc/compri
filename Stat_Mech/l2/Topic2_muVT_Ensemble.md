# Topic 2 — The Grand Canonical (μVT) Ensemble

**Read through the CH236 Ensembles notes (§1.6 intro and §1.6.1, pages 34–38), every equation explained**

*CH236 Statistical Thermodynamics · Topic 2, part 2 (μVT). Follows `Topic2_NVT_Ensemble.md`. The notes give only the final results for μVT ("only give the final results in this section"), so the missing derivation of Eq. 1.89 is filled in here (§6–§10), step by step, the same way the NVT derivation went.*

*Contents*

0. [What this part is about, and notation](#0)
1. [The problem and the picture (§1.6, §1.6.1, Fig. 1.8)](#1)
2. [How the ensembles fit inside each other (§1.6 intro)](#2)
3. [Labelling a member: what N and i mean](#3)
4. [The occupation table n_Ni](#4)
5. [The three constraints (Eqs. 1.86–1.88)](#5)
6. [Counting arrangements Ω for one table](#6)
7. [One table takes over; ln Ω and Stirling](#7)
8. [Lagrange multipliers: three constraints, three multipliers](#8)
9. [Normalising: the total weight D and p_Nj](#9)
10. [What is γ? The ideal-gas route to γ = −βμ (Eq. 1.89)](#10)
11. [The grand partition function Ξ (Eq. 1.90)](#11)
12. [The averages ⟨E⟩ and ⟨N⟩ (Eqs. 1.91–1.92)](#12)
13. [The thermodynamic partner of μVT: PV (Eqs. 1.93–1.94)](#13)
14. [Entropy and PV = kT ln Ξ (Eqs. 1.95–1.98)](#14)
15. [P, S, N (and E) from Ξ (Eqs. 1.99–1.101)](#15)
16. [The phase-space form (Eq. 1.102)](#16)
17. [Summary, typos in the notes, common slips, practice problems](#17)

---

<a name="0"></a>

# 0. What this part is about, and notation

**The problem.** In NVT every copy of the system had the same, fixed number of molecules $N$. Many real systems do not work that way — molecules move in and out:

- a liquid in equilibrium with its vapour,
- gas adsorbing onto a surface,
- a small open region inside a large fluid.

Here we do **not** control $N$. What the surroundings fix is the **chemical potential** $\mu$ (together with $T$). The grand canonical ensemble is built for exactly this situation; the notes say it is useful for computing **equilibrium between phases**. It is also the ensemble behind grand canonical Monte Carlo (GCMC).

**The plan of the notes (and of this file):**

1. Build the ensemble: walls that pass heat **and** molecules (§1–§2).
2. Describe each member by two labels, $N$ and $i$, and count members in a **table** $n_{Ni}$ (§3–§4).
3. Write the **three** constraints (§5).
4. Count arrangements, find the most probable table with **three** Lagrange multipliers (§6–§9). *(Missing from the notes; derived here.)*
5. Identify the new multiplier: $\gamma = -\beta\mu$, giving Eq. 1.89 (§10).
6. Define the **grand partition function** $\Xi$ and the averages (§11–§12).
7. Connect to thermodynamics: $PV = kT\ln\Xi$, and everything else from it (§13–§15).
8. Phase-space (classical) form (§16).

**Notation** (every symbol is defined again where it first appears)

| Symbol | Meaning |
|---|---|
| $N$ | number of molecules in **one member** (varies from member to member) |
| $i$, $j$ | label of a member's quantum state — the state of the **whole box**, for that $N$ |
| $E_i(N,V)$ | energy of a member that holds $N$ molecules and is in state $i$ |
| $\varepsilon$ | a **single-molecule** level (used only in examples) |
| $\eta$ | number of members (copies) in the ensemble |
| $n_{Ni}$ | number of **members** that hold $N$ molecules and are in state $i$ (not particles) |
| $E_T$ | total energy of the whole supersystem |
| $\mathcal N$ | total number of molecules in the whole supersystem |
| $\Omega$ | number of arrangements (§6–§9) — **not** the grand potential |
| $\Omega_G$ | grand potential, $\Omega_G = -PV$ (the notes write it as $\Omega$) |
| $\alpha$, $\beta$, $\gamma$ | Lagrange multipliers; found to be $\beta = 1/kT$, $\gamma = -\beta\mu$ |
| $M$ | a dummy summation letter for the molecule count (same meaning as $N$) |
| $w_{Nj}$ | unnormalised weight of cell $(N, j)$ |
| $D$ | total weight of the whole table (temporary name; becomes $\Xi$) |
| $p_{Nj}$ | probability that a member holds $N$ molecules **and** is in state $j$ |
| $P(N)$ | probability that a member holds $N$ molecules, **in any state** |
| $Q_N$ | canonical partition function of an $N$-molecule box ($= Q_{NVT}$) |
| $\Xi_{\mu VT}$ | grand partition function (Greek capital "xi") |
| $\langle X\rangle$ | ensemble average of $X$ (the notes write $\bar X$) |
| $\mu$ | chemical potential |
| $\Lambda$ | thermal de Broglie wavelength $h/\sqrt{2\pi mkT}$ |
| $x$ | shorthand $e^{-\gamma}V/\Lambda^3$ ($= e^{\beta\mu}V/\Lambda^3$), ideal gas only |
| $A$, $G$, $S$, $P$ | Helmholtz energy, Gibbs energy, entropy, pressure |

---

<a name="1"></a>

# 1. The problem and the picture (§1.6, §1.6.1, Fig. 1.8)

> *In the grand canonical ensemble each member of the ensemble at a fixed volume is surrounded by diathermal and permeable walls allowing for both thermal and chemical equilibrium to be established with the surroundings.*

**What changes compared with NVT — the walls.**

- NVT walls: **diathermal** (heat passes) but **impermeable** (molecules cannot pass).
- μVT walls: diathermal **and permeable** — both energy and molecules cross.

![NVT member vs μVT member: the wall decides what can cross](figures/fig30_muvt_walls.png)

| | NVT | μVT |
|---|---|---|
| fixed in every member | $N$, $V$, $T$ | $\mu$, $V$, $T$ |
| differs member to member | $E$ | $E$ **and** $N$ |

**How the ensemble is built (same trick as NVT):**

1. Make $\eta$ copies of the system, each with the same $V$, walls diathermal and permeable.
2. Put the whole collection in contact with a reservoir at fixed $T$ and $\mu$; let every member reach thermal **and** chemical equilibrium.
3. Isolate the whole collection (the **supersystem**).

Members can still trade energy and molecules with each other, but the supersystem as a whole is isolated, so its **total energy and total number of molecules are fixed**. Those fixed totals become the constraints of §5.

**Why $V$, $T$ and $\mu$ are the same in every member.**

- $V$: the walls do not move.
- $T$: every member reached **thermal** equilibrium with the same reservoir — heat stops flowing when temperatures match.
- $\mu$: every member reached **chemical** equilibrium with the same reservoir — molecules stop flowing (on average) when chemical potentials match.

Same pattern as NVT: equal $T$ stopped the net flow of energy; now equal $\mu$ also stops the net flow of molecules. $E$ and $N$ still fluctuate around their averages. The notes also remark that $\mu$ is tied to the pressure through the equation of state.

---

<a name="2"></a>

# 2. How the ensembles fit inside each other (§1.6 intro)

> *… one can then select from the grand ensemble, members with fixed values of N which could be used to form the canonical ensemble since V and T are fixed. … if one were to pick members from the canonical ensemble [with] fixed energy, E we could construct the microcanonical ensemble …*

- From the **grand** ensemble, pick only the members that happen to hold, say, $N = 50$. They all share $N$, $V$, $T$ → a **canonical** ensemble.
- From that canonical ensemble, pick only the members with one particular energy $E$ → a **microcanonical** (NVE) ensemble.

![Grand ⊃ canonical ⊃ microcanonical](figures/fig31_nested_ensembles.png)

So μVT ⊃ NVT ⊃ NVE: each is a **slice** of the bigger one. This picture comes back in §4 (a row of the table is a canonical ensemble) and §11 ($\Xi$ is a weighted sum of canonical $Q$'s).

---

<a name="3"></a>

# 3. Labelling a member: what N and i mean

In NVT one label described a member's state: the level $j$. In μVT members hold different numbers of molecules, so **two labels** are needed:

- **$N$ = how many molecules are inside that member** (that box).
- **$i$ = which energy state the *whole member* is in** — the state of the entire box with all $N$ of its molecules, **not** the level of a single molecule. Same idea as $E_j$ in NVT, which was the energy of the whole $N$-particle member.

The energy of that state is written $E_i(N,V)$: you need **both** labels to know the energy.

## 3.1 Member state vs particle levels

The notes' own example (Fig. 1.5, p. 21): two particles, **a** with 2 levels and **b** with 3 levels → $2\times3 = 6$ combinations, so the two-particle member has 6 states $E_1 \dots E_6$.

![A member state is one combination of particle levels](figures/fig34_member_vs_particle_levels.png)

$N = 2,\ i = 5$ means: the box holds 2 particles and is in its 5th state, $E_5 = \varepsilon_{a2} + \varepsilon_{b2}$. Here both particles happen to be in level 2 — a coincidence; $E_6 = \varepsilon_{a2} + \varepsilon_{b3}$ has them in different levels. **The member's $i$ never means "every particle is in level $i$".**

**Two levels of description:**

| | symbol | describes |
|---|---|---|
| particle level | lowercase $\varepsilon$ | where **one** molecule sits on its own ladder |
| member level | capital $E_i(N,V)$ | the state of the **whole box**, all $N$ molecules together |

The ensemble only ever uses the capital $E$: it treats each box as one unit and does not care how the energy is shared inside. This is also why the method works for **interacting** molecules, where the energy cannot be split into single-particle levels at all — the whole box still has well-defined states $E_i(N,V)$.

## 3.2 Special case: N = 1

With one molecule, the box's states **are** the molecule's levels — nothing to combine:

$$E_i(1,V) = \varepsilon_i$$

Only here does "$i = 3$" really mean "the molecule is in its level 3".

## 3.3 A three-particle example

Three particles a, b, c, each with 2 levels → $2^3 = 8$ member states. Listed the way the notes list Fig. 1.5:

| $i$ | combination | $i$ | combination |
|---|---|---|---|
| 1 | $\varepsilon_{a1}+\varepsilon_{b1}+\varepsilon_{c1}$ | 5 | $\varepsilon_{a2}+\varepsilon_{b1}+\varepsilon_{c1}$ |
| 2 | $\varepsilon_{a1}+\varepsilon_{b1}+\varepsilon_{c2}$ | 6 | $\varepsilon_{a2}+\varepsilon_{b1}+\varepsilon_{c2}$ |
| 3 | $\varepsilon_{a1}+\varepsilon_{b2}+\varepsilon_{c1}$ | 7 | $\varepsilon_{a2}+\varepsilon_{b2}+\varepsilon_{c1}$ |
| **4** | $\varepsilon_{a1}+\varepsilon_{b2}+\varepsilon_{c2}$ | 8 | $\varepsilon_{a2}+\varepsilon_{b2}+\varepsilon_{c2}$ |

$N = 3,\ i = 4$: a in its level 1, b and c in their level 2. Rows with more molecules have many more states (2, 4, 8 for $N = 1, 2, 3$ here) — another reason each row has its own list.

## 3.4 The number i is only a name tag

The numbering of states is a **convention**. Two common choices for the 8 states above (identical ladders, $\varepsilon_1 < \varepsilon_2$):

| arrangement (a, b, c) | notes' listing order | energy order |
|---|---|---|
| 1, 1, 1 | 1 | 1 |
| 1, 1, 2 | 2 | 2–4 (tie) |
| 1, 2, 1 | 3 | 2–4 (tie) |
| 1, 2, 2 | **4** | 5–7 (tie) |
| 2, 1, 1 | 5 | 2–4 (tie) |
| 2, 1, 2 | 6 | 5–7 (tie) |
| 2, 2, 1 | 7 | 5–7 (tie) |
| 2, 2, 2 | 8 | 8 |

Any numbering works, because **every formula sums over all $i$** ($\sum_i n_{Ni}$, $\sum_i n_{Ni}E_i$, $Q = \sum_i e^{-\beta E_i}$) and a sum does not depend on the order of its terms. Two rules keep a numbering valid:

1. every arrangement gets **exactly one** number (none missed, none counted twice);
2. the tag stays attached to its state everywhere (if state (2,2,2) is "4" in $E_4$, it is "4" in $n_{N4}$ too).

**Consequence:** column $i = 1$ in row $N = 2$ and column $i = 1$ in row $N = 3$ are **different energies** ($E_1(2,V) \ne E_1(3,V)$). Columns do not share an energy.

---

<a name="4"></a>

# 4. The occupation table n_Ni

> *Let $n_{Ni}$ represent the number of members in the ensemble possessing energy level $E_i$ with $N$ particles.*

**Definition.** $n_{Ni}$ = the number of **members** (boxes) that hold $N$ molecules **and** are in state $i$. It counts **boxes, not particles**. In NVT one distribution was a list $\{n_1, n_2, \dots\}$; now it is a whole **table**:

![The occupation table; one row is a canonical ensemble](figures/fig32_occupation_table.png)

**Reading the subscripts:** first subscript = **row** = $N$ (molecules per box); second = **column** = $i$ (state of the box). So $n_{32}$ = number of boxes that each hold 3 molecules and are in state 2.

## 4.1 A worked example: sorting 8 members

Take $\eta = 8$ members. Read each box's $N$ and $i$, then drop it into its cell:

![Sorting eight members into the table](figures/fig33_sorting_members.png)

| | $i = 1$ | $i = 2$ |
|---|---|---|
| $N = 1$ | 1 | 0 |
| $N = 2$ | 3 | 1 |
| $N = 3$ | 1 | 2 |

- $n_{21} = 3$: three boxes hold 2 molecules and are in state 1.
- $n_{12} = 0$: no box holds 1 molecule while in state 2.
- $n_{32} = 2$: two boxes hold 3 molecules and are in state 2.

## 4.2 Four different counts — keep them apart

| Symbol | Counts | Where |
|---|---|---|
| $N$ | particles | inside **one** box |
| $n_{Ni}$ | boxes of one kind $(N, i)$ | in the ensemble |
| $\eta = \sum_N\sum_i n_{Ni}$ | all boxes | Eq. 1.86 |
| $\mathcal N = \sum_N\sum_i n_{Ni}\,N$ | all particles | Eq. 1.88 |

The product $n_{Ni}\,N$ = how many particles the boxes of kind $(N,i)$ hold together (e.g. $n_{21}\times2 = 3\times2 = 6$).

## 4.3 Row sums vs column sums

- **Row sum** $\sum_i n_{Ni}$ = number of boxes holding exactly $N$ molecules, whatever their state. Meaningful (it groups boxes by $N$). In the example, row $N = 3$: $1 + 2 = 3$ boxes.
- **Column sum** $\sum_N n_{Ni}$ — **not** physically meaningful. The boxes in a column share only the tag "$i$"; they hold different $N$ and have different energies, and renumbering one row would change the sum. A physical quantity cannot depend on an arbitrary labelling.

---

<a name="5"></a>

# 5. The three constraints (Eqs. 1.86–1.88)

The supersystem is isolated, so three totals cannot change. Each is a sum over the **whole table**:

$$\sum_N\sum_i n_{Ni} = \eta \qquad N = 0,\dots,\infty,\quad i = 1,\dots,\infty \qquad\text{(Eq. 1.86)}$$

$$\sum_N\sum_i n_{Ni}\,E_i(N,V) = E_T \qquad\text{(Eq. 1.87)}$$

$$\sum_N\sum_i n_{Ni}\,N = \mathcal N \qquad\text{(Eq. 1.88)}$$

1. **(1.86) Total members** — add every cell. Same as NVT.
2. **(1.87) Total energy** — weight each cell by its energy, then add. Same as NVT.
   > **Typo:** the notes print only $\sum_i$ here. The sum over $N$ is needed: members with every $N$ contribute energy.
3. **(1.88) Total molecules** — weight each cell by its molecule count, then add. **New.** Molecules move between members but none leave the isolated supersystem.

| | NVT | μVT |
|---|---|---|
| distribution | list $\{n_i\}$ | table $\{n_{Ni}\}$ |
| constraints | $\eta$, $E_T$ | $\eta$, $E_T$, $\mathcal N$ |

## 5.1 Worked example (the 8-box table)

$$\eta = 1 + 0 + 3 + 1 + 1 + 2 = 8, \qquad \mathcal N = 1(1) + 1(0) + 2(3) + 2(1) + 3(1) + 3(2) = 18$$

$$E_T = 1\cdot E_1(1,V) + 0\cdot E_2(1,V) + 3\cdot E_1(2,V) + 1\cdot E_2(2,V) + 1\cdot E_1(3,V) + 2\cdot E_2(3,V)$$

Each energy carries its **count** in front — every box contributes its energy once, so the counts add to 8. (Writing $E_1(1,V) + E_1(2,V) + \dots$ without counts is a common slip.)

## 5.2 A molecule hops — what changes, what doesn't

One molecule hops from the $(N = 3, i = 1)$ box into the $(N = 1)$ box; say both end in state 1 of their new row. **Both** boxes become $N = 2$ boxes:

| | $i = 1$ | $i = 2$ |
|---|---|---|
| $N = 1$ | 0 | 0 |
| $N = 2$ | 5 | 1 |
| $N = 3$ | 0 | 2 |

$n_{31}: 1\to0$, $n_{11}: 1\to0$, $n_{21}: 3\to5$. Still $\eta = 8$ boxes and $\mathcal N = 6\times2 + 2\times3 = 18$ molecules — constraint 1.88 at work.

---

<a name="6"></a>

# 6. Counting arrangements Ω for one table (cf. NVT Eq. 1.9)

> *The derivation for the partition function in the grand ensemble follows a similar procedure as the canonical ensemble derivation, however the constraints now need to account for the varying number of particles in each of the sub-systems.* — the notes stop here and give only results. From here to §10 the derivation is filled in.

**What Ω counts.** The members are distinguishable copies — number them #1 … #η (each sits in its own place in the supersystem). A table says only **how many** members are of each kind, not **which** numbered member is which. $\Omega$ answers: *in how many ways can kinds be assigned to the numbered members so that the counts match the table?*

## 6.1 All members different: η!

Three members, three different kinds (a box with 1, 2, 3 molecules): member #1 can get any of 3 kinds, member #2 either of the 2 left, member #3 the last → $3\times2\times1 = 3! = 6$. For $\eta$ all-different members: $\eta!$.

## 6.2 Repeated kinds: divide by n!

Three members, two of them 2-molecule boxes and one a 3-molecule box. Tag the two identical boxes "a" and "b" to pretend they differ → $3! = 6$ orderings. Swapping a and b changes nothing real, so every real arrangement was counted $2!$ times:

![Dividing out swaps of identical members](figures/fig35_omega_swaps.png)

For a kind with $n$ members the tags can be shuffled in $n!$ ways → divide by $n!$ **for each kind**. In the table every **cell** $(N, i)$ is one kind:

$$\boxed{\;\Omega(\mathbf n) = \frac{\eta!}{\displaystyle\prod_N\prod_i n_{Ni}!}\;}$$

Same formula as NVT (Eq. 1.9); only the kinds now carry two labels. An empty cell gives $0! = 1$ and changes nothing.

**Examples.**

$$\text{8-box table: } \Omega = \frac{8!}{1!\,0!\,3!\,1!\,1!\,2!} = \frac{40320}{12} = 3360$$

$$\text{after the hop: } \Omega = \frac{8!}{5!\,1!\,2!} = \frac{40320}{240} = 168$$

---

<a name="7"></a>

# 7. One table takes over; ln Ω and Stirling (cf. NVT Eqs. 1.14–1.15, 1.19–1.20)

**Average occupation.** Many tables satisfy the three constraints. The supersystem is isolated, so (postulate) every arrangement is equally likely, and each table is weighted by its $\Omega$:

$$\bar n_{Nj} = \frac{\sum_{\mathbf n}\Omega(\mathbf n)\,n_{Nj}(\mathbf n)}{\sum_{\mathbf n}\Omega(\mathbf n)}, \qquad p_{Nj} = \frac{\bar n_{Nj}}{\eta}$$

($\sum_{\mathbf n}$ runs over every allowed table.)

**One table dominates.** Exactly as in NVT §6: as $\eta\to\infty$ every table with noticeable weight has the same fractions $n_{Nj}/\eta$ as the table $\mathbf n^*$ with the largest $\Omega$, so

$$p_{Nj} = \frac{n^*_{Nj}}{\eta}$$

**New task:** find the table that maximises $\Omega$ subject to Eqs. 1.86–1.88.

**ln Ω with Stirling** ($\ln N! \approx N\ln N - N$):

$$\ln\Omega = \ln\eta! - \sum_N\sum_i \ln n_{Ni}! \approx (\eta\ln\eta - \eta) - \sum_N\sum_i\big(n_{Ni}\ln n_{Ni} - n_{Ni}\big)$$

Since $\sum_N\sum_i n_{Ni} = \eta$ (Eq. 1.86), the $-\eta$ and $+\sum\sum n_{Ni}$ cancel:

$$\ln\Omega = \eta\ln\eta - \sum_N\sum_i n_{Ni}\ln n_{Ni}$$

(the NVT Eq. 1.20 with a double sum).

---

<a name="8"></a>

# 8. Lagrange multipliers: three constraints, three multipliers (cf. NVT Eqs. 1.24–1.26)

## 8.1 Why a new summation letter M

We will differentiate with respect to **one particular cell** $n_{Nj}$. Inside the sums, the letter is just a placeholder that runs over all values — any letter gives the same sum:

$$\sum_{M=1}^{3} M^2 = \sum_{N=1}^{3} N^2 = \sum_{k=1}^{3} k^2 = 14$$

If the sums also used $N$, one symbol would mean both "every row" (inside the sum) and "the one chosen row" (in the derivative). So the sums run over $M$ (rows) and $i$ (columns), and $(N, j)$ is kept for the chosen cell. $M$ means the same thing as $N$ — a molecule count.

## 8.2 The function to maximise

One penalty term per constraint, with multipliers $\alpha$, $\beta$ and a **new** one, $\gamma$:

$$
\begin{aligned}
u = {}& \eta\ln\eta - \sum_{M}\sum_{i} n_{Mi}\ln n_{Mi} \\
&- \alpha\Big(\sum_{M}\sum_{i} n_{Mi} - \eta\Big) \\
&- \beta\Big(\sum_{M}\sum_{i} n_{Mi}\,E_i(M,V) - E_T\Big) \\
&- \gamma\Big(\sum_{M}\sum_{i} n_{Mi}\,M - \mathcal{N}\Big)
\end{aligned}
$$

## 8.3 Differentiate with respect to one cell n_Nj

In every sum only the term of that one cell contains $n_{Nj}$; all other cells are different variables and give 0:

| Term | $\partial/\partial n_{Nj}$ |
|---|---|
| $\eta\ln\eta$ | $0$ |
| $-\sum\sum n_{Mi}\ln n_{Mi}$ | $-(\ln n_{Nj} + 1)$ (product rule) |
| $-\alpha(\dots)$ | $-\alpha$ |
| $-\beta(\dots)$ | $-\beta E_j(N,V)$ |
| $-\gamma(\dots)$ | $-\gamma N$ |

**Why $-\gamma N$ and not $-\gamma$.** Write the $\gamma$-sum out for a small table (rows $M = 1,2,3$, columns $i = 1,2$):

$$\sum_{M}\sum_{i} n_{Mi}\,M = n_{11}\cdot1 + n_{12}\cdot1 + n_{21}\cdot2 + n_{22}\cdot2 + n_{31}\cdot3 + n_{32}\cdot3$$

$$\frac{\partial}{\partial n_{32}}\Big(\dots + \underbrace{n_{32}\cdot 3}_{\text{only this term}}\Big) = 3 = N$$

In the $\alpha$-sum each cell is multiplied by 1 → derivative 1. In the $\gamma$-sum each cell is multiplied by its own molecule count → the derivative picks out the chosen cell's count $N$. (Likewise the $\beta$-sum picks out that cell's energy $E_j(N,V)$.)

## 8.4 The most probable table

Setting the total to zero:

$$-\ln n_{Nj} - 1 - \alpha - \beta E_j(N,V) - \gamma N = 0$$

With $\alpha' = 1 + \alpha$:

$$\boxed{\;n^*_{Nj} = e^{-\alpha'}\,e^{-\beta E_j(N,V)}\,e^{-\gamma N}\;}$$

| factor | comes from | does |
|---|---|---|
| $e^{-\alpha'}$ | $\eta$ (1.86) | same for every cell |
| $e^{-\beta E_j(N,V)}$ | $E_T$ (1.87) | falls with energy |
| $e^{-\gamma N}$ | $\mathcal N$ (1.88) — **new** | depends on the molecule count |

---

<a name="9"></a>

# 9. Normalising: the total weight D and p_Nj (cf. NVT Eqs. 1.27–1.29)

**Weights.** Each cell gets an unnormalised weight

$$w_{Nj} = e^{-\beta E_j(N,V)}\,e^{-\gamma N}$$

The weights say which cells are more likely relative to each other, but they do not add to 1 — not probabilities yet.

**Definition of D** — the total weight of every cell of the table:

$$\boxed{\;D \equiv \sum_{M}\sum_{i} w_{Mi} = \sum_{M}\sum_{i} e^{-\beta E_i(M,V)}\,e^{-\gamma M}\;}$$

**Eliminating $\alpha'$.** Sum $n^*_{Nj}$ over all cells and use Eq. 1.86:

$$e^{-\alpha'}\,D = \eta \quad\Longrightarrow\quad e^{-\alpha'} = \frac{\eta}{D}$$

$$p_{Nj} = \frac{n^*_{Nj}}{\eta} = \frac{w_{Nj}}{D} = \frac{e^{-\beta E_j(N,V)}\,e^{-\gamma N}}{\displaystyle\sum_{M}\sum_{i} e^{-\beta E_i(M,V)}\,e^{-\gamma M}}$$

and $\sum\sum p_{Nj} = D/D = 1$. $D$ does the job $Q$ did in NVT ($p_j = e^{-\beta E_j}/Q$), but over the whole table.

**Small example** (made-up weights, 2 × 2 table): $w_{11} = 4$, $w_{12} = 2$, $w_{21} = 1$, $w_{22} = 1$ → $D = 8$, so $p_{11} = 0.5$, $p_{12} = 0.25$, $p_{21} = p_{22} = 0.125$ (sum = 1).

**D added row by row.** Along row $M$, $e^{-\gamma M}$ is the same for every $i$, and $\sum_i e^{-\beta E_i(M,V)}$ is the canonical partition function of an $M$-molecule box, $Q_M$:

![The denominator grouped row by row](figures/fig36_row_sums_QN.png)

$$D = \sum_{M} e^{-\gamma M}\,Q_M$$

(Example: rows $4 + 2 = 6$ and $1 + 1 = 2$ → $D = 8$, same as before.)

---

<a name="10"></a>

# 10. What is γ? The ideal-gas route to γ = −βμ (Eq. 1.89)

**The goal.** $\gamma$ came out as a bare multiplier, just as $\beta$ did in NVT. The NVT notes found $\beta$'s meaning by computing something for the ideal gas and comparing with known thermodynamics (§1.2.4, via the pressure). We do the same: compute $\langle N\rangle$ for the ideal gas and compare with the ideal-gas $\mu$ (Eq. 1.74). The energy constraint is the same as in NVT, so $\beta = 1/kT$. (A general argument, valid for any system, comes in §14.)

## 10.1 D for the ideal gas

Ideal gas (Eq. 1.72; exponent $N$, not $3N$): $\;Q_N = \dfrac{1}{N!}\left(\dfrac{V}{\Lambda^3}\right)^N$

$$D = \sum_{N=0}^{\infty} e^{-\gamma N}\,\frac{1}{N!}\left(\frac{V}{\Lambda^3}\right)^N$$

Merge the two $N$-th powers ($e^{-\gamma N} = (e^{-\gamma})^N$ and $a^Nb^N = (ab)^N$):

$$e^{-\gamma N}\left(\frac{V}{\Lambda^3}\right)^N = \left(e^{-\gamma}\,\frac{V}{\Lambda^3}\right)^N$$

Name the bracket (it does not depend on $N$):

$$x \equiv e^{-\gamma}\,\frac{V}{\Lambda^3} \qquad\Longrightarrow\qquad D = \sum_{N=0}^{\infty}\frac{x^N}{N!} = 1 + x + \frac{x^2}{2!} + \frac{x^3}{3!} + \cdots = e^{x}$$

*Check, $x = 2$:* $1 + 2 + 2 + 1.333 + 0.667 + 0.267 + 0.089 + \dots = 7.389 = e^2$ ✓

## 10.2 P(N): the probability of N molecules, in any state

$p_{Nj}$ is one **cell** ($N$ molecules **and** state $j$). To average the molecule count we only need how likely each $N$ is, whatever the state — one whole **row**:

![p_Nj is one cell, P(N) is one row](figures/fig39_cell_vs_row.png)

**Definition:**

$$P(N) \equiv \sum_j p_{Nj} = p_{N1} + p_{N2} + p_{N3} + \cdots$$

$N$ is fixed; the sum is over the **states** $j$, not over particles. (Cards: $p_{Nj}$ is "the 7 of hearts"; $P(N)$ is "any heart". Suit ↔ $N$, rank ↔ $j$.) In the 2 × 2 example: $P(1) = 0.5 + 0.25 = 0.75$, $P(2) = 0.125 + 0.125 = 0.25$, and $P(1) + P(2) = 1$.

**In terms of $Q_N$ and $D$** (any system). Along a row, $e^{-\gamma N}$ and $D$ do not depend on $j$:

$$P(N) = \sum_j \frac{e^{-\beta E_j(N,V)}\,e^{-\gamma N}}{D} = \frac{e^{-\gamma N}}{D}\sum_j e^{-\beta E_j(N,V)} = \frac{e^{-\gamma N}\,Q_N}{D}$$

(weight of row $N$ ÷ total weight).

**Ideal gas.** Row weight $= x^N/N!$, $D = e^x$:

$$P(N) = \frac{x^N\,e^{-x}}{N!}, \qquad \sum_N P(N) = e^{-x}\sum_N\frac{x^N}{N!} = e^{-x}e^{x} = 1\ ✓$$

This is a **Poisson distribution**: the number of molecules in an open ideal-gas box fluctuates exactly that way. For $x = 2$: $P(0) = e^{-2} = 0.135$, $P(1) = P(2) = 0.271$, $P(3) = 0.180$, $P(4) = 0.090$, …

## 10.3 The average ⟨N⟩

**What it is:** the average number of molecules per member over the whole ensemble — multiply each value by its probability and add:

$$\langle N\rangle = \sum_N N\,P(N)$$

*Why this is the average:* with $P(1) = 0.75$, $P(2) = 0.25$, picture 8 members — 6 with $N = 1$, 2 with $N = 2$. Total molecules $= 6 + 4 = 10$; average $= 10/8 = 1.25 = 1(0.75) + 2(0.25)$.

**Ideal gas.** $e^{-x}$ is the same in every term, so it comes out of the sum ($2\cdot3 + 2\cdot5 = 2(3+5)$):

$$\langle N\rangle = \sum_{N=0}^{\infty} N\,\frac{x^N e^{-x}}{N!} = e^{-x}\,S, \qquad S \equiv \sum_{N=0}^{\infty} N\,\frac{x^N}{N!}$$

**Evaluating $S$.** $S$ is the $e^x$ series with an extra factor $N$ in each term. Since $N! = N\,(N-1)!$, the $N$ cancels:

| $N$ | term $N\,x^N/N!$ | cancel the $N$ | take one $x$ out |
|---|---|---|---|
| 0 | $0$ | — (term vanishes) | — |
| 1 | $1\cdot x/1!$ | $x/0!$ | $x\cdot1$ |
| 2 | $2\cdot x^2/2!$ | $x^2/1!$ | $x\cdot x$ |
| 3 | $3\cdot x^3/3!$ | $x^3/2!$ | $x\cdot x^2/2!$ |
| 4 | $4\cdot x^4/4!$ | $x^4/3!$ | $x\cdot x^3/3!$ |
| 5 | $5\cdot x^5/5!$ | $x^5/4!$ | $x\cdot x^4/4!$ |

$$S = x\left(1 + x + \frac{x^2}{2!} + \frac{x^3}{3!} + \cdots\right) = x\,e^{x}$$

General form of the same steps: the $N = 0$ term is 0, so start at $N = 1$; $N/N! = 1/(N-1)!$; $x^N = x\cdot x^{N-1}$; rename $K = N - 1$ (only relabels the terms, $K$ runs from 0):

$$\sum_{N=1}^{\infty}\frac{x^N}{(N-1)!} = x\sum_{N=1}^{\infty}\frac{x^{N-1}}{(N-1)!} = x\sum_{K=0}^{\infty}\frac{x^K}{K!} = x\,e^x$$

A single term gives one piece of the series (e.g. the $N = 5$ term gives $x\cdot x^4/4!$); $e^x$ appears only after all pieces are added.

$$\langle N\rangle = e^{-x}\cdot x\,e^{x} = x$$

*Check, $x = 2$:* $\sum N P(N) = 0 + 0.271 + 0.541 + 0.541 + 0.361 + 0.180 + 0.072 + 0.024 + \dots \approx 2.0$ ✓

## 10.4 Solving for γ

$x$ contains $\gamma$, so $\langle N\rangle = x$ can be turned around. Recall the symbols: $V$ = box volume; $\Lambda = h/\sqrt{2\pi mkT}$ = thermal de Broglie wavelength (a length set by mass and $T$); $V/\Lambda^3$ = number of cubes of side $\Lambda$ that fit in the box.

1. $\langle N\rangle = e^{-\gamma}\,\dfrac{V}{\Lambda^3}$
2. Multiply by $\Lambda^3/V$: $\;e^{-\gamma} = \dfrac{\langle N\rangle\,\Lambda^3}{V}$
3. Take $\ln$ ($\ln e^{-\gamma} = -\gamma$): $\;-\gamma = \ln\!\left(\dfrac{\langle N\rangle\,\Lambda^3}{V}\right)$
4. $$\gamma = -\ln\!\left(\frac{\langle N\rangle\,\Lambda^3}{V}\right)$$

**Meaning of $\langle N\rangle\Lambda^3/V$:** number density × $\Lambda^3$ = average number of molecules in one $\Lambda$-sized cube.

![Box divided into Λ-cubes](figures/fig37_lambda_cubes.png)

*Size:* argon at 300 K, 1 bar: $\langle N\rangle\Lambda^3/V \approx 1\times10^{-7}$ (NVT P6), so $\gamma \approx -\ln(10^{-7}) \approx +16$.

## 10.5 Comparing with thermodynamics

**$\mu$ recalled.** $\mu = (\partial A/\partial N)_{V,T}$ with $A = -kT\ln Q$ — the free-energy cost of adding one molecule. For the ideal gas, Stirling gives $\ln Q = N\ln(V/\Lambda^3) - N\ln N + N$; differentiating, $\partial\ln Q/\partial N = \ln(V/\Lambda^3) - \ln N$, so (Eq. 1.74):

$$\mu = kT\left(\ln\frac{N}{V} + \ln\Lambda^3\right) = kT\ln\!\left(\frac{N\Lambda^3}{V}\right)$$

1. In an open system the measured $N$ is the average: $N \to \langle N\rangle$.
2. Divide by $kT$ ($1/kT = \beta$):
$$\beta\mu = \ln\!\left(\frac{\langle N\rangle\Lambda^3}{V}\right)$$
3. Side by side:
$$\gamma = -\ln\!\left(\frac{\langle N\rangle\Lambda^3}{V}\right), \qquad \beta\mu = +\ln\!\left(\frac{\langle N\rangle\Lambda^3}{V}\right)$$

Same logarithm, opposite sign:

$$\boxed{\;\gamma = -\beta\mu = -\frac{\mu}{kT}\;}$$

*Size:* argon, $\beta\mu \approx -16$, i.e. $\mu \approx -16\,kT$. A dilute gas has a large **negative** $\mu$: adding a molecule to a very spread-out gas lowers the free energy.

**Meaning.** NVT: *temperature enters as the Lagrange multiplier enforcing energy conservation.* μVT: **chemical potential enters as the multiplier enforcing conservation of molecules.**

## 10.6 The result: Eq. 1.89

$e^{-\gamma N} = e^{-(-\beta\mu)N} = e^{\beta\mu N}$, so

$$\boxed{\;p_{Nj} = \frac{e^{-\beta E_j(N,V)}\,e^{\beta N\mu}}{\displaystyle\sum_{M=0}^{\infty}\sum_{i} e^{-\beta E_i(M,V)}\,e^{\beta M\mu}} = \frac{e^{-\beta E_j(N,V)}\,e^{\beta N\mu}}{\Xi_{\mu VT}}\;}\qquad\text{(Eq. 1.89)}$$

The factor $e^{\beta\mu N}$: the higher the reservoir's $\mu$, the more strongly members with **more** molecules are favoured. (The notes use $N, j$ as the summation letters in the denominator too; same value — the denominator is just a number.)

---

<a name="11"></a>

# 11. The grand partition function Ξ (Eq. 1.90)

**Definition.** $\Xi_{\mu VT}$ is the denominator of $p_{Nj}$ — the total weight of every cell — i.e. $D$ with $\gamma = -\beta\mu$:

$$\Xi_{\mu VT} = \sum_{N=0}^{\infty}\sum_j e^{-\beta E_j(N,V)}\,e^{\beta N\mu} = \sum_{N=0}^{\infty} Q_{NVT}\,e^{\beta N\mu} \qquad\text{(Eq. 1.90)}$$

> *Note that the grand partition function is a sum over the canonical ensemble partition function with different values of N.*

**Two jobs, as $Q$ had in NVT:** (1) normalises the probabilities; (2) its logarithm gives all the thermodynamics ($PV = kT\ln\Xi$, §14).

![Ξ as a weighted sum of canonical partition functions](figures/fig38_xi_sum.png)

This is the formula version of §2: the grand ensemble is a collection of canonical ensembles, one per $N$, each weighted by $e^{\beta\mu N}$.

| piece | handles |
|---|---|
| $Q_{NVT}$ | the energy — how the states of an $N$-molecule box are weighted at $T$ (nothing new) |
| $e^{\beta N\mu}$ | the molecule count — exchange with the reservoir (the only new ingredient) |

**The $N = 0$ term.** An empty box has exactly one state, with energy 0, so $Q_0 = e^{0} = 1$ and

$$\Xi = 1 + Q_1\,e^{\beta\mu} + Q_2\,e^{2\beta\mu} + Q_3\,e^{3\beta\mu} + \cdots$$

**Ideal gas** (from §10.1 with $e^{-\gamma} = e^{\beta\mu}$):

$$\Xi_{\mu VT} = \sum_{N=0}^{\infty}\frac{1}{N!}\left(e^{\beta\mu}\frac{V}{\Lambda^3}\right)^N = \exp\!\left(e^{\beta\mu}\,\frac{V}{\Lambda^3}\right), \qquad \ln\Xi = e^{\beta\mu}\frac{V}{\Lambda^3}$$

---

<a name="12"></a>

# 12. The averages ⟨E⟩ and ⟨N⟩ (Eqs. 1.91–1.92)

Both $E$ and $N$ differ from member to member; thermodynamics measures their **averages**. Recipe for any quantity $X$: value in each cell × that cell's probability, summed over the whole table:

$$\langle X\rangle = \sum_N\sum_j X_{Nj}\,p_{Nj}$$

$$\langle E\rangle = \sum_{N=0}^{\infty}\sum_j E_j(N,V)\,\frac{e^{-\beta E_j(N,V)}\,e^{\beta N\mu}}{\Xi_{\mu VT}} \qquad\text{(Eq. 1.91)}$$

$$\langle N\rangle = \sum_{N=0}^{\infty}\sum_j N\,\frac{e^{-\beta E_j(N,V)}\,e^{\beta N\mu}}{\Xi_{\mu VT}} \qquad\text{(Eq. 1.92)}$$

(The notes write these averages with an overbar, $\bar E$ and $\bar N$; here $\langle E\rangle$, $\langle N\rangle$.) In NVT no formula like 1.92 was needed: $N$ was the same in every member.

**Worked example** (2 × 2 table, made-up energies):

| cell $(N, j)$ | $p_{Nj}$ | $N$ | $E_j(N,V)$ |
|---|---|---|---|
| (1, 1) | 0.5 | 1 | 0 |
| (1, 2) | 0.25 | 1 | 1 |
| (2, 1) | 0.125 | 2 | 1 |
| (2, 2) | 0.125 | 2 | 2 |

$$\langle N\rangle = 1(0.5) + 1(0.25) + 2(0.125) + 2(0.125) = 1.25, \qquad \langle E\rangle = 0(0.5) + 1(0.25) + 1(0.125) + 2(0.125) = 0.625$$

Same probabilities; only the column you multiply by changes.

**Shortcut for ⟨N⟩.** Only $e^{\beta\mu N}$ depends on $\mu$; differentiating brings down $\beta N$:

$$\frac{\partial\Xi}{\partial\mu} = \sum_N\sum_j \beta N\,e^{-\beta E_j(N,V)}\,e^{\beta\mu N}$$

Divide by $\beta\,\Xi$; the right side becomes Eq. 1.92, and $\frac{1}{\Xi}\frac{\partial\Xi}{\partial\mu} = \frac{\partial\ln\Xi}{\partial\mu}$:

$$\langle N\rangle = kT\left(\frac{\partial\ln\Xi}{\partial\mu}\right)_{V,T}$$

— the notes' Eq. 1.101, reached there by a different route. *Ideal-gas check:* $kT\,\partial(e^{\beta\mu}V/\Lambda^3)/\partial\mu = e^{\beta\mu}V/\Lambda^3$ ✓ (same as §10.3).

---

<a name="13"></a>

# 13. The thermodynamic partner of μVT: PV (Eqs. 1.93–1.94)

**What we're after.** In NVT the bridge was $A = -kT\ln Q$, because $A$ is the thermodynamic function whose **natural variables** are $N, V, T$ — the quantities NVT holds fixed. For μVT we need the function whose natural variables are $\mu, V, T$.

| ensemble | fixed | thermodynamic partner | bridge |
|---|---|---|---|
| canonical | $N, V, T$ | $A(N,V,T)$ | $A = -kT\ln Q$ |
| grand | $\mu, V, T$ | $PV(\mu,V,T)$, i.e. $\Omega_G = -PV$ | $PV = kT\ln\Xi$ (§14) |

> **Symbol clash:** the notes write the grand potential as $\Omega$. That is **not** the $\Omega$ (number of arrangements) of §6–§7. Here it is $\Omega_G$.

**1. $G = \mu N$ (one component).** At fixed $T$, $P$, doubling the amount doubles $G$: $G = N\,g(T,P)$. Then $\mu = (\partial G/\partial N)_{T,P} = g$, so $G = \mu N$ — the Euler relation the notes quote ($A = -PV + \sum_i \mu_i N_i$ for $c$ components).

**2. Eq. 1.93.** With $G = A + PV$:

$$A + PV = \mu N \quad\Longrightarrow\quad \boxed{\;PV = \mu N - A\;} \qquad\text{(Eq. 1.93)}, \qquad \Omega_G \equiv A - \mu N = -PV$$

**3. Eq. 1.94.** Product rule, $d(\mu N) = N\,d\mu + \mu\,dN$:

$$d(PV) = N\,d\mu + \mu\,dN - dA$$

Substitute $dA = -S\,dT - P\,dV + \mu\,dN$:

$$d(PV) = N\,d\mu + \mu\,dN + S\,dT + P\,dV - \mu\,dN$$

$$\boxed{\;d(PV) = S\,dT + P\,dV + N\,d\mu\;} \qquad\text{(Eq. 1.94)}$$

> **Typo:** the first line of Eq. 1.94 is printed $N\,d\mu - \mu\,dN - dA$. The product rule gives $+\mu\,dN$; with the minus sign the two $\mu\,dN$ terms would not cancel, yet the (correct) last line shows them cancelling.

**4. What it says.** Only $dT$, $dV$, $d\mu$ appear: $PV$ is a natural function of exactly the variables μVT holds fixed. Each coefficient is a partial derivative:

$$S = \left(\frac{\partial(PV)}{\partial T}\right)_{V,\mu}, \qquad P = \left(\frac{\partial(PV)}{\partial V}\right)_{T,\mu}, \qquad N = \left(\frac{\partial(PV)}{\partial\mu}\right)_{T,V}$$

(At fixed $T$ and $\mu$ the pressure of a fluid is fixed, so $PV$ just grows in proportion to $V$ and $\partial(PV)/\partial V = P$ — consistent.)

---

<a name="14"></a>

# 14. Entropy and PV = kT ln Ξ (Eqs. 1.95–1.98)

**Goal.** Connect $\Xi$ to $PV$, the way NVT connected $Q$ to $A$: compute the entropy two ways and compare (NVT §14–§15).

**1. Eq. 1.95 — the entropy of the ensemble.** The same formula as NVT §14, now summed over every cell:

$$S = -k\sum_{N=0}^{\infty}\sum_j p_{Nj}\ln p_{Nj} \qquad\text{(Eq. 1.95)}$$

**2. Take the log of $p_{Nj}$** (Eq. 1.89; log of a product is a sum, log of a quotient a difference):

$$\ln p_{Nj} = -\beta E_j(N,V) + \beta N\mu - \ln\Xi$$

**3. Substitute:**

$$S = -k\sum_N\sum_j p_{Nj}\big(-\beta E_j + \beta N\mu - \ln\Xi\big) = k\beta\sum\sum p_{Nj}E_j - k\beta\mu\sum\sum p_{Nj}N + k\ln\Xi\sum\sum p_{Nj}$$

**4. Recognise the sums:** $\sum\sum p_{Nj}E_j = \langle E\rangle$, $\sum\sum p_{Nj}N = \langle N\rangle$, $\sum\sum p_{Nj} = 1$, and $k\beta = 1/T$:

$$S = \frac{\langle E\rangle}{T} - \frac{\mu\langle N\rangle}{T} + k\ln\Xi_{\mu VT} \qquad\text{(Eq. 1.96)}$$

**5. Thermodynamics.** From $PV = \mu N - A$ (1.93) and $A = E - TS$: $PV = \mu N - E + TS$, so

$$S = \frac{E}{T} - \frac{\mu N}{T} + \frac{PV}{T} \qquad\text{(Eq. 1.97)}$$

**6. Compare 1.96 and 1.97.** The first two terms match; so must the last:

$$\frac{PV}{T} = k\ln\Xi \quad\Longrightarrow\quad \boxed{\;PV = kT\ln\Xi_{\mu VT}\;}\qquad\text{(Eq. 1.98)}, \qquad \Omega_G = -kT\ln\Xi$$

the grand-ensemble version of $A = -kT\ln Q$.

**7. The general proof that $\gamma = -\beta\mu$** (promised in §10). Redo steps 1–4 with $\beta$ and $\gamma$ still unknown ($p_{Nj} = e^{-\beta E_j}e^{-\gamma N}/D$):

$$S = k\beta\langle E\rangle + k\gamma\langle N\rangle + k\ln D$$

Compare with 1.97 term by term ($E$ and $N$ can be changed independently, so their coefficients must match):

$$k\beta = \frac1T \Rightarrow \beta = \frac{1}{kT}, \qquad k\gamma = -\frac{\mu}{T} \Rightarrow \gamma = -\frac{\mu}{kT} = -\beta\mu, \qquad k\ln D = \frac{PV}{T}$$

No ideal gas needed — this holds for any system.

**8. Ideal-gas check.** $\ln\Xi = e^{\beta\mu}V/\Lambda^3 = \langle N\rangle$ (§10–§11), so

$$PV = kT\ln\Xi = \langle N\rangle kT$$

— the ideal-gas law. ✓

---

<a name="15"></a>

# 15. P, S, N (and E) from Ξ (Eqs. 1.99–1.101)

Combine $d(PV) = S\,dT + P\,dV + N\,d\mu$ (1.94) with $PV = kT\ln\Xi$ (1.98):

$$P = \frac{kT\ln\Xi}{V} \qquad\text{(Eq. 1.99 — just 1.98 divided by } V)$$

$$S = \left(\frac{\partial(PV)}{\partial T}\right)_{\mu,V} = k\ln\Xi + kT\left(\frac{\partial\ln\Xi}{\partial T}\right)_{\mu,V} \qquad\text{(Eq. 1.100, product rule on } kT\ln\Xi)$$

$$\langle N\rangle = \left(\frac{\partial(PV)}{\partial\mu}\right)_{V,T} = kT\left(\frac{\partial\ln\Xi}{\partial\mu}\right)_{V,T} \qquad\text{(Eq. 1.101; same as Sec. 12)}$$

and the energy from 1.97: $\;\langle E\rangle = TS + \mu\langle N\rangle - PV$.

**Note on 1.100:** the derivative is at fixed $\mu$ and $V$. $e^{\beta\mu} = e^{\mu/kT}$ still depends on $T$ — don't forget it.

## 15.1 Worked example: everything for the ideal gas

$\ln\Xi = e^{\mu/kT}\,V/\Lambda^3$, with $1/\Lambda^3 = (2\pi mkT/h^2)^{3/2} \propto T^{3/2}$.

- **$\langle N\rangle$:** $kT\,\partial\ln\Xi/\partial\mu = \ln\Xi$, so $\langle N\rangle = \ln\Xi$.
- **$P$:** $P = kT\ln\Xi/V = \langle N\rangle kT/V$ ✓
- **$S$:** at fixed $\mu, V$,
$$\left(\frac{\partial\ln\Xi}{\partial T}\right)_{\mu,V} = \ln\Xi\left(-\frac{\mu}{kT^2} + \frac{3}{2T}\right)$$
$$S = k\ln\Xi + kT\ln\Xi\left(-\frac{\mu}{kT^2} + \frac{3}{2T}\right) = k\langle N\rangle\left(\frac52 - \beta\mu\right)$$
With $\beta\mu = \ln(\langle N\rangle\Lambda^3/V)$:
$$S = \langle N\rangle k\left[\ln\frac{V}{\langle N\rangle\Lambda^3} + \frac52\right]$$
— the same (Sackur–Tetrode) entropy as NVT Eq. 1.73 (corrected). ✓
- **$E$:** $\langle E\rangle = TS + \mu\langle N\rangle - PV = \langle N\rangle kT(\tfrac52 - \beta\mu) + \mu\langle N\rangle - \langle N\rangle kT = \tfrac32\langle N\rangle kT$ ✓

The grand ensemble reproduces every NVT result for the ideal gas, as it must for a large system.

---

<a name="16"></a>

# 16. The phase-space form (Eq. 1.102)

For classical systems the sum over states becomes a phase-space integral (NVT §25), term by term in $N$:

$$\Xi_{\mu VT} = \sum_{N=0}^{\infty}\frac{1}{\sigma\,N!\,h^{sN}}\int\!\!\cdots\!\!\int e^{-\beta H(\mathbf p,\mathbf q)}\,e^{\beta\mu N}\,d\mathbf p^{sN}\,d\mathbf q^{sN} \qquad\text{(Eq. 1.102)}$$

- $s$ = coordinates per molecule (3 for an atom), $\sigma$ = symmetry number, $N!$ for identical molecules, $h^{sN}$ makes it dimensionless — all exactly as in the classical $Q$ (NVT Eqs. 1.82–1.83).
- Each $N$-term is $e^{\beta\mu N}$ × the classical $Q_N$: again "a sum over canonical partition functions".

**Atoms with $H = \text{kinetic} + U(\mathbf r_1,\dots,\mathbf r_N)$.** The momentum integrals give $\Lambda^{-3N}$, so $Q_N = Z_N/(N!\,\Lambda^{3N})$ with $Z_N = \int e^{-\beta U}\,d\mathbf r_1\cdots d\mathbf r_N$. Defining the **activity** $z \equiv e^{\beta\mu}/\Lambda^3$ (units of 1/volume):

$$\Xi = \sum_{N=0}^{\infty}\frac{z^N}{N!}\,Z_N$$

*Ideal gas:* $U = 0 \Rightarrow Z_N = V^N \Rightarrow \Xi = e^{zV}$ — same as §11 ✓.

**Connection to simulation (GCMC).** Grand canonical Monte Carlo samples configurations with probability $\propto z^N e^{-\beta U}/N!$. The standard acceptance rules follow directly from that weight ($\Delta U$ = energy change of the move):

- insert a molecule: $\;\min\!\left[1,\ \dfrac{zV}{N+1}\,e^{-\beta\Delta U}\right]$
- delete a molecule: $\;\min\!\left[1,\ \dfrac{N}{zV}\,e^{-\beta\Delta U}\right]$

---

<a name="17"></a>

# 17. Summary, typos, common slips and practice problems

## 17.1 The chain of results

```
members exchange heat AND molecules; supersystem isolated
        │  label each member by (N, i); count members in a table n_Ni
        ▼
three constraints                      Σ n = η,  Σ n E_i(N,V) = E_T,  Σ n N = 𝒩     (1.86–1.88)
        │  Ω = η!/Π_N Π_i n_Ni!,  n* dominates, Stirling
        ▼
Lagrange (α, β, γ)                     n*_Nj = e^{-α'} e^{-βE_j(N,V)} e^{-γN}
        │  normalise (Σ n* = η)
        ▼
p_Nj = e^{-βE_j} e^{-γN} / D           D = Σ_N e^{-γN} Q_N
        │  ideal gas: ⟨N⟩ = e^{-γ}V/Λ³ ; compare μ = kT ln(NΛ³/V)
        ▼
γ = −βμ                                p_Nj = e^{-βE_j(N,V)} e^{βNμ} / Ξ             (1.89)
        │
        ▼
grand partition function               Ξ = Σ_N Q_NVT e^{βNμ}                          (1.90)
        │  averages; PV = μN − A, d(PV) = S dT + P dV + N dμ
        ▼
entropy S = −k ΣΣ p ln p   ⇒           PV = kT ln Ξ                                    (1.95–1.98)
        │
        ▼
P = kT ln Ξ / V,  S = k ln Ξ + kT (∂ln Ξ/∂T)_{μ,V},  N = kT (∂ln Ξ/∂μ)_{V,T}           (1.99–1.101)
        │  sum over states → phase-space integral
        ▼
Ξ = Σ_N (1/σN!h^{sN}) ∫ e^{-βH} e^{βμN} dp dq = Σ_N z^N Z_N / N!                     (1.102)
```

## 17.2 Master formula table

| Quantity | Formula | Eq. |
|---|---|---|
| members / energy / molecules | $\sum\sum n_{Ni} = \eta$, $\sum\sum n_{Ni}E_i(N,V) = E_T$, $\sum\sum n_{Ni}N = \mathcal N$ | 1.86–1.88 |
| arrangements of a table | $\Omega = \eta!/\prod_N\prod_i n_{Ni}!$ | §6 |
| most probable table | $n^*_{Nj} = e^{-\alpha'}e^{-\beta E_j(N,V)}e^{-\gamma N}$ | §8 |
| multipliers | $\beta = 1/kT$, $\gamma = -\beta\mu$ | §10, §14 |
| probability of a cell | $p_{Nj} = e^{-\beta E_j(N,V)}e^{\beta N\mu}/\Xi$ | 1.89 |
| probability of $N$ | $P(N) = e^{\beta\mu N}Q_N/\Xi$ | §10.2 |
| grand partition function | $\Xi = \sum_N Q_{NVT}\,e^{\beta N\mu}$, $Q_0 = 1$ | 1.90 |
| averages | $\langle E\rangle = \sum\sum E_j p_{Nj}$, $\langle N\rangle = \sum\sum N p_{Nj}$ | 1.91–1.92 |
| Euler / grand potential | $PV = \mu N - A$, $\Omega_G = -PV$ | 1.93 |
| differential | $d(PV) = S\,dT + P\,dV + N\,d\mu$ | 1.94 |
| entropy | $S = -k\sum\sum p\ln p = \langle E\rangle/T - \mu\langle N\rangle/T + k\ln\Xi$ | 1.95–1.96 |
| bridge | $PV = kT\ln\Xi$ | 1.98 |
| pressure | $P = kT\ln\Xi/V$ | 1.99 |
| entropy from Ξ | $S = k\ln\Xi + kT(\partial\ln\Xi/\partial T)_{\mu,V}$ | 1.100 |
| molecules from Ξ | $\langle N\rangle = kT(\partial\ln\Xi/\partial\mu)_{V,T}$ | 1.101 |
| energy | $\langle E\rangle = TS + \mu\langle N\rangle - PV$ | 1.97 |
| ideal gas | $\Xi = \exp(e^{\beta\mu}V/\Lambda^3)$, $\langle N\rangle = \ln\Xi$, $P(N)$ Poisson | §10–§11 |
| phase space | $\Xi = \sum_N \frac{1}{\sigma N!h^{sN}}\int e^{-\beta H}e^{\beta\mu N}d\mathbf p\,d\mathbf q = \sum_N z^NZ_N/N!$ | 1.102 |

## 17.3 NVT vs μVT side by side

| | NVT | μVT |
|---|---|---|
| walls | diathermal, impermeable | diathermal, permeable |
| fixed | $N, V, T$ | $\mu, V, T$ |
| distribution | list $\{n_i\}$ | table $\{n_{Ni}\}$ |
| $\Omega$ | $\eta!/\prod_i n_i!$ | $\eta!/\prod_N\prod_i n_{Ni}!$ |
| constraints | $\eta$, $E_T$ | $\eta$, $E_T$, $\mathcal N$ |
| multipliers | $\alpha$, $\beta$ | $\alpha$, $\beta$, $\gamma$ |
| probability | $p_j = e^{-\beta E_j}/Q$ | $p_{Nj} = e^{-\beta E_j(N,V)}e^{\beta\mu N}/\Xi$ |
| partition function | $Q = \sum_j e^{-\beta E_j}$ | $\Xi = \sum_N Q_N e^{\beta\mu N}$ |
| bridge | $A = -kT\ln Q$ | $PV = kT\ln\Xi$ |
| natural differential | $dA = -S\,dT - P\,dV + \mu\,dN$ | $d(PV) = S\,dT + P\,dV + N\,d\mu$ |

## 17.4 Typos and notes on the text

| Where | Printed | Correct / note |
|---|---|---|
| §1.6 | "only give the final results" | derivation of 1.89 omitted — filled in §6–§10 here |
| §1.6.1 text | collection "placed in thermal contact" with the reservoir | thermal **and chemical** contact (walls are permeable) |
| Eq. 1.87 | $\sum_i n_{Ni}E_i = E_T$ | $\sum_N\sum_i n_{Ni}E_i(N,V) = E_T$ |
| Eqs. 1.89–1.90 | same letters $N, j$ in numerator and denominator sums | harmless; clearer with other dummy letters ($M, i$) in the denominator |
| Eq. 1.93 context | $\Omega$ for the grand potential | clashes with $\Omega$ = arrangements; written $\Omega_G$ here |
| Eq. 1.94, lines 1–2 | $N\,d\mu - \mu\,dN - dA$ | $N\,d\mu + \mu\,dN - dA$ |
| Eq. 1.102 | $\sigma N!$ | strictly $\sigma^N N!$ (same point as Eq. 1.83) |

## 17.5 Common slips

1. **$n_{Ni}$ counts members (boxes), not particles.** $N$ counts particles inside one box.
2. **First subscript = row = $N$; second = column = $i$.** $n_{12}$ and $n_{21}$ are different cells.
3. **$i$ is the state of the whole box**, not the level of each particle. Only for $N = 1$ do they coincide.
4. **Columns don't share an energy:** $E_1(2,V) \ne E_1(3,V)$. Row sums are meaningful; column sums are not.
5. **$E_T$ needs the counts:** $\sum\sum n_{Ni}E_i(N,V)$, not $\sum E_i$.
6. **Ω divides by $n_{Ni}!$ for every cell**; empty cells give $0! = 1$.
7. **The $\gamma$-derivative gives $-\gamma N$**, the chosen cell's molecule count — not $-\gamma$.
8. **Sign:** $\gamma = -\beta\mu$, so the factor is $e^{+\beta\mu N}$.
9. **$P(N)$ sums over states $j$ at fixed $N$** — not over particles.
10. **$Q_0 = 1$:** the empty box has one state, energy 0.
11. **Thermodynamic $N$ and $E$ in μVT are averages**, $\langle N\rangle$ and $\langle E\rangle$.
12. **$d(\mu N) = N\,d\mu + \mu\,dN$** (Eq. 1.94 sign typo).
13. **In Eq. 1.100 hold $\mu$ fixed, not $\beta\mu$**: $e^{\mu/kT}$ still depends on $T$.
14. **Two different Ω's:** arrangements (§6) vs grand potential $\Omega_G = -PV$.

## 17.6 Practice problems

**P1.** For the 8-box table of §4.1, find $\eta$, $\mathcal N$ and the number of boxes holding exactly 2 molecules.
<details><summary>Answer</summary>

$\eta = 8$; $\mathcal N = 1 + 6 + 2 + 3 + 6 = 18$; row $N = 2$: $3 + 1 = 4$ boxes.
</details>

**P2.** Compute $\Omega$ for the table after the hop ($n_{21} = 5$, $n_{22} = 1$, $n_{32} = 2$). Is it larger or smaller than 3360?
<details><summary>Answer</summary>

$8!/(5!\,1!\,2!) = 40320/240 = 168$ — smaller: piling 5 members into one cell leaves fewer ways to arrange them.
</details>

**P3.** Differentiate $\sum_M\sum_i n_{Mi}E_i(M,V)$ with respect to $n_{21}$.
<details><summary>Answer</summary>

Only the $n_{21}$ term survives: $E_1(2,V)$.
</details>

**P4.** Ideal gas with $x = 2$: find $P(0)$ and $P(3)$.
<details><summary>Answer</summary>

$P(0) = e^{-2} = 0.135$ (box empty); $P(3) = 2^3e^{-2}/3! = 0.180$.
</details>

**P5.** In the 2 × 2 weight example ($w = 4, 2, 1, 1$), what is $p_{21}$, and what do all four probabilities add to?
<details><summary>Answer</summary>

$p_{21} = 1/8 = 0.125$; the four add to $0.5 + 0.25 + 0.125 + 0.125 = 1$.
</details>

**P6.** For the ideal gas $\langle N\rangle = e^{\beta\mu}V/\Lambda^3$. If the reservoir's $\mu$ is raised by $kT$ (at fixed $T$, $V$), by what factor does $\langle N\rangle$ change? If $\langle N\rangle$ increases at fixed $V$, $T$, does $\gamma$ go up or down?
<details><summary>Answer</summary>

$\beta\mu$ rises by 1, so $\langle N\rangle$ is multiplied by $e \approx 2.72$ (exponential in $\mu$). $\gamma = -\ln(\langle N\rangle\Lambda^3/V)$ goes **down** (μ goes up).
</details>

**P7.** Show that for the ideal gas $PV = \langle N\rangle kT$ starting from $\Xi$.
<details><summary>Answer</summary>

$\ln\Xi = e^{\beta\mu}V/\Lambda^3$; $\langle N\rangle = kT\,\partial\ln\Xi/\partial\mu = e^{\beta\mu}V/\Lambda^3 = \ln\Xi$; then $PV = kT\ln\Xi = \langle N\rangle kT$.
</details>

**P8 (adsorption → Langmuir).** $M$ independent surface sites, each empty or holding one molecule of energy $\varepsilon_s$ (the lattice model of NVT §22: $Q_N = \frac{M!}{N!(M-N)!}e^{-N\beta\varepsilon_s}$). The surface exchanges molecules with a gas at chemical potential $\mu$. Find $\Xi$ and the fractional coverage $\theta = \langle N\rangle/M$.
<details><summary>Answer</summary>

$\Xi = \sum_{N=0}^{M}\binom{M}{N}\big(e^{\beta(\mu-\varepsilon_s)}\big)^N = \big(1 + e^{\beta(\mu-\varepsilon_s)}\big)^M$ (binomial theorem).
$\langle N\rangle = kT\,\partial\ln\Xi/\partial\mu = M\,\dfrac{e^{\beta(\mu-\varepsilon_s)}}{1 + e^{\beta(\mu-\varepsilon_s)}}$, so $\theta = \dfrac{1}{1 + e^{-\beta(\mu-\varepsilon_s)}}$.
With the ideal-gas $\mu = \mu^0(T) + kT\ln P$ (Eq. 1.75): $e^{\beta\mu} = e^{\beta\mu^0}P$, giving $\theta = \dfrac{KP}{1 + KP}$ with $K = e^{\beta(\mu^0-\varepsilon_s)}$ — the **Langmuir isotherm**. Much easier in μVT than in NVT.
</details>

**P9 (fluctuations, stretch).** Show that $\langle N^2\rangle - \langle N\rangle^2 = kT\,(\partial\langle N\rangle/\partial\mu)_{V,T}$. Evaluate it for the ideal gas and find the relative fluctuation $\sqrt{\langle N^2\rangle - \langle N\rangle^2}/\langle N\rangle$.
<details><summary>Answer</summary>

$\langle N\rangle = \sum_N N e^{\beta\mu N}Q_N/\Xi$. Differentiating with respect to $\mu$: the numerator gives $\beta\sum N^2 e^{\beta\mu N}Q_N/\Xi = \beta\langle N^2\rangle$; the $1/\Xi$ gives $-\langle N\rangle\cdot\frac{1}{\Xi}\frac{\partial\Xi}{\partial\mu} = -\beta\langle N\rangle^2$. So $\partial\langle N\rangle/\partial\mu = \beta(\langle N^2\rangle - \langle N\rangle^2)$.
Ideal gas: $kT\,\partial\langle N\rangle/\partial\mu = \langle N\rangle$ (Poisson: variance = mean). Relative fluctuation $= 1/\sqrt{\langle N\rangle}$ — for $\langle N\rangle = 10^{20}$, about $10^{-10}$. That is why μVT and NVT give the same thermodynamics for large systems.
</details>
