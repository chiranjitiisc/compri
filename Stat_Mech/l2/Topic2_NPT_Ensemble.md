# Topic 2 — The Isothermal–Isobaric (NPT) Ensemble

**Derived from scratch with the same recipe as NVT and μVT, every step shown**

*CH236 Statistical Thermodynamics · Topic 2, part 3 (NPT). Follows `Topic2_NVT_Ensemble.md` and `Topic2_muVT_Ensemble.md`. The course notes only name the isothermal–isobaric ensemble (§1.6, p. 34) and do not derive it. This file builds it in the same way the notes built NVT and μVT: make an ensemble of copies, count arrangements, maximise with Lagrange multipliers, find what the multipliers mean, then connect to thermodynamics. Equation numbers such as "Eq. 1.48" refer to the course notes.*

*Contents*

0. [What this part is about, and notation](#0)
1. [The problem: fixed pressure instead of fixed volume](#1)
2. [The walls decide the ensemble: the eight combinations](#2)
3. [Why there is no μPT ensemble (and why NVE is fine)](#3)
4. [Building the NPT ensemble](#4)
5. [Labelling a member: volume V and state i](#5)
6. [The occupation table n_Vi](#6)
7. [The three constraints](#7)
8. [Counting arrangements Ω](#8)
9. [ln Ω and Stirling](#9)
10. [Lagrange multipliers: three constraints, three multipliers](#10)
11. [Normalising: the total weight D and p_Vj](#11)
12. [What is β? Slicing the ensemble at one volume](#12)
13. [What is γ? The ideal-gas route to γ = βP](#13)
14. [The isothermal–isobaric partition function Δ](#14)
15. [The thermodynamic partner of NPT: G](#15)
16. [Entropy and G = −kT ln Δ](#16)
17. [Everything else from Δ: ⟨V⟩, S, μ, ⟨H⟩, ⟨E⟩](#17)
18. [Fluctuations: volume (κ_T) and enthalpy (C_P)](#18)
19. [The ideal gas, worked completely](#19)
20. [Why NPT and NVT agree for large N](#20)
21. [NPT in simulations: barostats and Monte Carlo volume moves](#21)
22. [Summary, common slips, practice problems](#22)

---

<a name="0"></a>

# 0. What this part is about, and notation

**The problem.** In NVT every copy of the system sits in a rigid box, so its volume is fixed. Most real systems are not held that way:

- a beaker open to the air (the atmosphere fixes the pressure),
- a liquid under a piston,
- a crystal on a bench, which expands when heated.

What the surroundings fix here is the **pressure** $P$ (together with the temperature $T$). The volume is free to change. The isothermal–isobaric ensemble, or NPT ensemble, is built for exactly this situation. It is also the ensemble behind `fix npt` in MD and behind NPT Monte Carlo.

**The plan of this file:**

1. Why the walls decide which ensemble you get, and why "μPT" is not one (§1–§3).
2. Build the ensemble with walls that pass heat and can **slide** (§4).
3. Describe each member by two labels, volume $V$ and state $i$, and count members in a **table** $n_{Vi}$ (§5–§6).
4. Write the **three** constraints (§7).
5. Count arrangements and find the most probable table with **three** Lagrange multipliers (§8–§11).
6. Identify the multipliers: $\beta = 1/kT$ and $\gamma = \beta P$ (§12–§13).
7. Define the **isothermal–isobaric partition function** $\Delta$ (§14).
8. Connect to thermodynamics: $G = -kT\ln\Delta$, and everything else from it (§15–§17).
9. Fluctuations, the full ideal gas, why NPT agrees with NVT, and simulations (§18–§21).

**Notation** (each symbol is defined again where it first appears)

| Symbol | Meaning |
|---|---|
| $N$ | number of molecules in **one member**, the same in every member |
| $V$ | volume of one member (differs from member to member); also the label of a volume slot |
| $\delta V$ | spacing of the ladder of allowed volumes used for counting (§5.1) |
| $V_0$ | a fixed reference volume that makes $\Delta$ dimensionless (§14.2) |
| $i$, $j$ | label of a member's quantum state, the state of the **whole box** |
| $E_i(N,V)$ | energy of state $i$ for a member with $N$ molecules and volume $V$ |
| $\varepsilon$ | an energy unit, used only in the toy examples |
| $\eta$ | number of members (copies) in the ensemble |
| $n_{Vi}$ | number of **members** that have volume $V$ **and** are in state $i$ |
| $E_T$ | total energy of the whole supersystem |
| $\mathcal V$ | total volume of the whole supersystem (script V) |
| $\Omega$ | number of arrangements of the members (§8) |
| $\alpha$, $\beta$, $\gamma$ | Lagrange multipliers; found to be $\beta = 1/kT$, $\gamma = \beta P$ |
| $V'$ | a dummy summation letter for volume (same meaning as $V$) |
| $w_{Vj}$ | unnormalised weight of cell $(V, j)$ |
| $D$ | total weight of the whole table (temporary name; becomes $\Delta$) |
| $p_{Vj}$ | probability that a member has volume $V$ **and** is in state $j$ |
| $\mathcal P(V)$ | probability that a member has volume $V$, **in any state** |
| $p(V)$ | probability **density** of the volume once $V$ is continuous (§13–§14) |
| $Q(N,V,T)$ | canonical (NVT) partition function of a box of volume $V$ |
| $\Delta(N,P,T)$ | isothermal–isobaric partition function (Greek capital "delta") |
| $H$ | enthalpy $E + PV$; for one cell $H_{Vj} = E_j(N,V) + PV$ |
| $G$ | Gibbs energy, $G = E - TS + PV$ |
| $\kappa_T$ | isothermal compressibility, $-\frac{1}{V}\left(\frac{\partial V}{\partial P}\right)_{T,N}$ |
| $C_P$ | heat capacity at constant pressure |
| $\Lambda$ | thermal de Broglie wavelength $h/\sqrt{2\pi mkT}$ |
| $I_N$ | the integral $\int_0^\infty V^N e^{-\gamma V}\,dV$ (§13) |
| $\mu_\text{res}$ | chemical potential of a particle reservoir (§3) |
| $\langle X\rangle$ | ensemble average of $X$ (the notes write $\bar X$) |
| $\sigma_X^2$ | variance $\langle X^2\rangle - \langle X\rangle^2$ |

> **Two symbol clashes to watch.**
> (1) $P$ is the **pressure**. The probability of a volume is written $\mathcal P(V)$ (curly P) so the two are never confused.
> (2) $\Delta$ on its own is the **partition function**. A change in something is always written out, for example $V' - V$, never as $\Delta V$.

---

<a name="1"></a>

# 1. The problem: fixed pressure instead of fixed volume

**A simple example.** Put a gas in a cylinder closed by a piston that can slide freely, and set a weight on the piston. Stand the cylinder in a water bath.

![One system under a weighted piston, and the NPT ensemble of copies](figures/fig40_npt_walls.png)

- The cross-section of the cylinder is $A = 0.01\ \text{m}^2$ (10 cm × 10 cm) and the weight is $F = 1000$ N. The pressure on the gas is

$$P = \frac{F}{A} = \frac{1000\ \text{N}}{0.01\ \text{m}^2} = 1.0\times10^{5}\ \text{Pa} = 1\ \text{bar}$$

- If the gas gets a little extra energy, it pushes the piston up. The weight does not change, so $P$ stays at 1 bar while $V$ grows.
- The bath fixes $T$. Energy flows through the metal walls, so the energy $E$ of the gas fluctuates as well.

| | NVT (rigid box) | NPT (weighted piston) |
|---|---|---|
| fixed | $N$, $V$, $T$ | $N$, $P$, $T$ |
| fluctuates | $E$ | $E$ **and** $V$ |

**What we want from the NPT ensemble:**

1. the probability that a system held at fixed $N$, $P$, $T$ has volume $V$ **and** is in state $j$;
2. a partition function that collects all of these probabilities;
3. its link to thermodynamics. For NVT the link was $A = -kT\ln Q$ (Eq. 1.49). For NPT it will be the Gibbs energy, $G = -kT\ln\Delta$ (§16).

---

<a name="2"></a>

# 2. The walls decide the ensemble: the eight combinations

**Two kinds of quantity.**

- **Extensive** quantities ("amounts") double when you double the system: $E$, $V$, $N$.
- **Intensive** quantities ("conditions") do not depend on the size: $T$, $P$, $\mu$. A drop of water and a lake can both be at 300 K and 1 bar.

**They come in pairs.** Each pair is an intensive "push" plus the extensive "amount" that moves when you push:

| Pair | Wall that fixes the amount | Wall that fixes the condition |
|---|---|---|
| $T \leftrightarrow E$ | insulating (no heat passes): $E$ fixed | conducting (heat passes): $T$ fixed |
| $P \leftrightarrow V$ | rigid (cannot move): $V$ fixed | movable (slides): $P$ fixed |
| $\mu \leftrightarrow N$ | sealed (no molecules pass): $N$ fixed | permeable (molecules pass): $\mu$ fixed |

A wall cannot be rigid and movable at the same time. So you can never fix both members of a pair, and a combination such as "$N$, $V$, $P$" is impossible. From each pair you pick exactly one, which gives $2 \times 2 \times 2 = 8$ combinations:

| Energy wall | Volume wall | Particle wall | Fixed | Name |
|---|---|---|---|---|
| insulating | rigid | sealed | $N, V, E$ | microcanonical (`fix nve`) |
| conducting | rigid | sealed | $N, V, T$ | canonical |
| insulating | movable | sealed | $N, P, H$ | isoenthalpic–isobaric (`fix nph`) |
| conducting | movable | sealed | $N, P, T$ | **isothermal–isobaric (this file)** |
| conducting | rigid | permeable | $\mu, V, T$ | grand canonical |
| insulating | rigid or movable | permeable | $\mu$, with $V$ or $P$, and an energy-like quantity | possible on paper, almost never used |
| conducting | movable | permeable | $\mu, P, T$ | **not an ensemble for a large system (§3)** |

**Why the third row fixes $H$ and not $E$.** Insulate the cylinder of §1 and let the piston rise by 1 cm.

- The volume grows by $A \times 0.01\ \text{m} = 0.01 \times 0.01 = 1\times10^{-4}\ \text{m}^3$.
- The gas pushes the weight up, so it does work $P \times (\text{volume gained}) = 10^5 \times 10^{-4} = 10$ J. Check: lifting 1000 N through 0.01 m also takes $1000 \times 0.01 = 10$ J ✓.
- The walls are insulating, so that 10 J comes out of the gas: $E$ drops by 10 J.
- $PV$ rises by $P \times 10^{-4} = 10$ J.
- So $E + PV$ changes by $-10 + 10 = 0$.

The reason: $PV = \frac{F}{A}\,(A\,h) = F\,h$, where $h$ is the height of the piston. That is exactly the potential energy of the weight. So $E + PV$ is the total energy of gas plus weight, and nothing else can change it. That total is the enthalpy $H \equiv E + PV$.

---

<a name="3"></a>

# 3. Why there is no μPT ensemble (and why NVE is fine)

Fixing three things is not the problem, since NVE also fixes three. What matters is **what kind** of thing you fix. NVE fixes three amounts. μPT would fix three conditions and no amount.

## 3.1 μ, P and T cannot be chosen independently

Start from the μVT result, Eq. 1.94:

$$d(PV) = S\,dT + P\,dV + N\,d\mu$$

The product rule also gives

$$d(PV) = P\,dV + V\,dP$$

Set the two equal:

$$P\,dV + V\,dP = S\,dT + P\,dV + N\,d\mu$$

$P\,dV$ appears on both sides, so it cancels:

$$V\,dP = S\,dT + N\,d\mu$$

Move $S\,dT$ to the left:

$$N\,d\mu = V\,dP - S\,dT \qquad\Longrightarrow\qquad d\mu = \frac{V}{N}\,dP - \frac{S}{N}\,dT$$

This is the **Gibbs–Duhem equation**. If $T$ and $P$ are fixed, then $dT = 0$ and $dP = 0$, so $d\mu = 0$. Once $T$ and $P$ are chosen, the system's $\mu$ is already decided; call it $\mu(T,P)$. So $(\mu, P, T)$ is really only **two** independent numbers.

## 3.2 What happens if you try

Connect a system at fixed $T$ and $P$ to a particle reservoir with chemical potential $\mu_\text{res}$. Molecules flow from high $\mu$ to low $\mu$. Take argon at 300 K and 1 bar, where $\beta\mu(T,P) = -16.14$ (the number is worked out in §19):

| Reservoir | What happens | Why |
|---|---|---|
| $\beta\mu_\text{res} = -16.0$ (higher) | molecules flow in **forever** | at fixed $T$, $P$ the system's $\mu$ stays at $-16.14\,kT$ however big it gets, so it never catches up |
| $\beta\mu_\text{res} = -16.2$ (lower) | the system **empties** to $N = 0$ | the flow out never stops either |
| $\beta\mu_\text{res} = -16.14$ (equal) | $N$ **drifts** with no limit | there is no driving force at any size: $N = 10$ and $N = 10^{23}$ are equally acceptable |

None of the three gives a definite, large system.

## 3.3 What fixes the size of a system

Flow of molecules stops only when

$$\mu_\text{inside} = \mu_\text{res}$$

So everything comes down to one question: **does $\mu_\text{inside}$ change as molecules come in?**

- If it does, it eventually reaches $\mu_\text{res}$ and the flow stops at one definite number of molecules $N^*$.
- If it does not, it never catches up, and the flow never stops.

**An everyday version.** Connect each of these to a gas cylinder at 1.1 bar:

- **A rigid bottle starting at 1.0 bar.** Gas flows in. The bottle cannot expand, so its pressure rises (1.02, 1.05, 1.08, …) until it reaches 1.1 bar, and then the flow stops. The bottle ends up holding one definite amount of gas.
- **A cylinder with a weighted piston set to 1.0 bar.** Gas flows in and the piston just rises. The weight keeps the pressure inside at 1.0 bar, so it never reaches 1.1 bar and the flow goes on until the supply runs out.

(For the same gas at the same $T$, higher $\mu$ means higher pressure, so "the pressures become equal" here is the same as "the $\mu$ values become equal".)

**The same thing with numbers.** For an ideal gas the μVT derivation gave (μVT §10.5)

$$\mu = kT\ln\!\left(\frac{N\Lambda^3}{V}\right)$$

so $\mu$ depends **only on the density** $N/V$. Reservoir: argon at 300 K, $\beta\mu_\text{res} = -16.14$ (which is argon at 1 bar, density $2.41\times10^{25}\ \text{m}^{-3}$). Compare a rigid box of $1\ \mu\text{m}^3$ (μVT) with a piston held at 1 bar (μPT):

| $N$ inside | Rigid box: $N/V$ (m⁻³) | Rigid box: $\beta\mu_\text{inside}$ | Piston: $V$ (μm³) | Piston: $N/V$ (m⁻³) | Piston: $\beta\mu_\text{inside}$ |
|---|---|---|---|---|---|
| $1.2\times10^7$ | $1.2\times10^{25}$ | $-16.84$ (below → flow in) | 0.50 | $2.41\times10^{25}$ | $-16.14$ |
| $2.4\times10^7$ | $2.4\times10^{25}$ | $-16.15$ (≈ equal → stop) | 0.99 | $2.41\times10^{25}$ | $-16.14$ |
| $4.8\times10^7$ | $4.8\times10^{25}$ | $-15.45$ (above → flow out) | 1.99 | $2.41\times10^{25}$ | $-16.14$ |

- Rigid box: doubling $N$ doubles the density, so $\beta\mu$ goes up by $\ln 2 = 0.69$. The flow stops at $N^* = 2.41\times10^7$.
- Piston: $V$ grows in step with $N$, the density never changes, so $\mu$ never changes.

![What fixes the size: μ inside rises with N in a rigid box but stays flat under a piston](figures/fig41_npt_what_sets_size.png)

The rising line crosses $\mu_\text{res}$ at exactly one point, $N^*$. The flat line either never meets it (molecules flow in forever, or out forever) or lies exactly on it (every $N$ is an equilibrium). Either way, no single size is picked.

**The "anchor".** The quantity that fixes the size is an **extensive quantity held fixed**, because it makes the $\mu$ line slope:

- μVT: $V$ is fixed, so more molecules means higher density and higher $\mu$. One $N^*$.
- NPT: $N$ is fixed by the sealed walls. No molecules flow at all, so the size is set directly.
- μPT: $V$ grows with $N$, the density and $\mu$ stay constant, and nothing selects a size.

## 3.4 Why NVE is fine and μPT is not

Take three samples of argon of different sizes:

| Sample | $N$ | $V$ | $E = \frac32 NkT$ | $T$ | $P$ | $\beta\mu$ |
|---|---|---|---|---|---|---|
| A | $2.4\times10^7$ | ≈ 1 μm³ | $1.5\times10^{-13}$ J | 300 K | 1 bar | −16.1 |
| B | $4.8\times10^7$ | ≈ 2 μm³ | $3.0\times10^{-13}$ J | 300 K | 1 bar | −16.1 |
| C | $9.6\times10^7$ | ≈ 4 μm³ | $6.0\times10^{-13}$ J | 300 K | 1 bar | −16.1 |

![Same T, P and μ for three different sizes](figures/fig42_npt_same_muPT_sizes.png)

- The NVE labels $(N, V, E)$ are different for each sample, so they pick out exactly one.
- The μPT labels $(\mu, P, T)$ are identical for all three, so they cannot tell A, B and C apart.

**Counting.** A one-component system needs **three independent numbers** to pin it down. NVE gives three: $N$, $V$, $E$. Once you have them, $T$, $P$ and $\mu$ follow (for sample A: $T = 2E/3Nk = 300$ K, $P = NkT/V = 1$ bar, $\beta\mu = -16.1$). μPT gives only **two** independent numbers dressed up as three (Gibbs–Duhem, §3.1). The missing number is the size.

**The walls tell the same story.**

- NVE: every wall is closed (insulating, rigid, sealed). Nothing can cross, so nothing can run away.
- μPT: every wall is open (conducting, movable, permeable). Going from A to B to C leaves $T$, $P$ and $\mu$ unchanged, so growing costs nothing and shrinking gains nothing. No force pulls the system back to one size.

## 3.5 The free energy μPT would give is zero

Each ensemble gives one free energy. Start from μVT's Eq. 1.93 and $A = E - TS$:

$$PV = \mu N - A = \mu N - E + TS$$

Move every term to the left:

$$E - TS + PV - \mu N = 0$$

This is the Euler relation for a one-component system. It is equivalent to $G = \mu N$, since $E - TS + PV = G$.

| Ensemble | Its free energy | Value |
|---|---|---|
| NVT | $E - TS$ | $A$ |
| NPT | $E - TS + PV$ | $G$ |
| μVT | $E - TS - \mu N$ | $-PV$ |
| μPT | $E - TS + PV - \mu N$ | **0 for every large system** |

A free energy that is always zero carries no information. §19.7 checks this with the ideal gas: the μPT sum turns into a geometric series that either blows up or describes only a handful of molecules.

## 3.6 The rule, and one exception

**Rule.** An ensemble describes a definite large system only if **at least one amount** ($N$, $V$ or $E$; or $H$ in NPH) is fixed. Seven of the eight wall combinations pass. μPT is the only one that fixes no amount.

**Exception.** For very **small** systems (a cluster, a single macromolecule) surface and size effects add correction terms to Gibbs–Duhem, so the "0" above is no longer exactly zero. Terrell Hill's thermodynamics of small systems uses the μPT ensemble for exactly that reason.

---

<a name="4"></a>

# 4. Building the NPT ensemble

**What changes compared with NVT: the walls.**

- NVT walls: **diathermal** (heat passes), **impermeable** (molecules cannot pass), **rigid**.
- NPT walls: diathermal, impermeable, and **movable**. Each wall between two members can slide like a piston, so one member can grow only if its neighbour shrinks.

**How the ensemble is built (the same trick as NVT and μVT; see the right half of the figure in §1):**

1. Make $\eta$ copies of the system. Each has the same $N$. The walls between copies are diathermal, impermeable and movable.
2. Put the whole collection in contact with a reservoir at temperature $T$ and pressure $P$ until every member is in thermal **and mechanical** equilibrium with it.
3. Wrap the whole collection in an **insulating, rigid, sealed** outer box. The collection, now called the **supersystem**, is isolated.

Members can still trade energy (through the walls) and volume (by sliding the walls) with each other. But the supersystem as a whole is isolated, so two totals are fixed:

- $E_T$, the **total energy** of all $\eta$ members (the outer box is insulating);
- $\mathcal V$, the **total volume** of all $\eta$ members (the outer box is rigid).

These fixed totals become the constraints of §7.

**Why $N$, $T$ and $P$ are the same in every member.**

- $N$: the walls are sealed.
- $T$: every member reached **thermal** equilibrium with the same reservoir. Heat stops flowing (on average) when temperatures match.
- $P$: every member reached **mechanical** equilibrium with the same reservoir. A movable wall stops moving (on average) when the pressures on its two sides match.

The pattern is the same as before: equal $T$ stops the net flow of energy, equal $\mu$ (in μVT) stopped the net flow of molecules, and now equal $P$ stops the net "flow" of volume. $E$ and $V$ still fluctuate about their averages.

| | NVT | μVT | NPT |
|---|---|---|---|
| walls between members | rigid, conducting, sealed | rigid, conducting, permeable | **movable**, conducting, sealed |
| same in every member | $N, V, T$ | $\mu, V, T$ | $N, P, T$ |
| differs member to member | $E$ | $E$, $N$ | $E$, **$V$** |
| fixed for the supersystem | $\eta$, $E_T$ | $\eta$, $E_T$, total molecules $\mathcal N$ | $\eta$, $E_T$, **$\mathcal V$** |
| thermodynamic partner | $A$ | $PV$ | **$G$** |

**How NPT contains NVT.** From the NPT ensemble, pick only the members that happen to have one particular volume, say $V = 2$. They all share $N$, $V$ and $T$, so together they form a **canonical** ensemble. From that canonical ensemble, pick only the members with one particular energy and you have a **microcanonical** ensemble. So NPT ⊃ NVT ⊃ NVE, each a slice of the bigger one. This picture comes back in §11 (a row of the table is an NVT ensemble), §12 (it identifies $\beta$) and §14 ($\Delta$ is a weighted sum of NVT $Q$'s).

---

<a name="5"></a>

# 5. Labelling a member: volume V and state i

To describe one member completely we need **two** labels: its volume $V$ and its quantum state $i$.

## 5.1 A ladder of volumes

Volume is continuous, but counting needs separate slots. So for now pretend the walls can only stop at a ladder of positions. That gives allowed volumes

$$V_1,\ V_2,\ V_3,\ \dots \qquad\text{spaced by a small step } \delta V$$

In §13 and §14 the step $\delta V$ is made very small and the sum over volumes becomes an integral. Every physical result will turn out not to depend on $\delta V$.

## 5.2 The energy of state i depends on V

$E_i(N,V)$ is the energy of the **whole box** (all $N$ molecules) in state $i$, as in μVT §3. The new point is that it depends on the volume.

For a particle in a cubic box of side $L$, Eq. 1.34 gives

$$E_{n_x,n_y,n_z} = \frac{h^2}{8mL^2}\left(n_x^2 + n_y^2 + n_z^2\right)$$

With $V = L^3$, we have $L = V^{1/3}$ and $L^2 = V^{2/3}$, so

$$E_{n_x,n_y,n_z} = \frac{h^2}{8m\,V^{2/3}}\left(n_x^2 + n_y^2 + n_z^2\right) \;\propto\; V^{-2/3}$$

**The same state sits lower in a bigger box.** Toy numbers, taking the lower state as $4\varepsilon$ and the upper one as $8\varepsilon$ when $V = 1$ ($\varepsilon$ is just an energy unit):

| $V$ | $V^{-2/3}$ | $E_1 = 4\varepsilon\,V^{-2/3}$ | rounded | $E_2 = 8\varepsilon\,V^{-2/3}$ | rounded |
|---|---|---|---|---|---|
| 1 | 1.000 | $4.00\varepsilon$ | $4\varepsilon$ | $8.00\varepsilon$ | $8\varepsilon$ |
| 2 | 0.630 | $2.52\varepsilon$ | $2.5\varepsilon$ | $5.04\varepsilon$ | $5\varepsilon$ |
| 3 | 0.481 | $1.92\varepsilon$ | $2\varepsilon$ | $3.85\varepsilon$ | $4\varepsilon$ |

The rounded energies are used in the toy example from §6 on.

**Why this matters: each state pushes on the walls.** The NVT notes (p. 18) defined the pressure of state $j$ as $P_j = -\left(\partial E_j/\partial V\right)_N$. For $E \propto V^{-2/3}$:

$$\frac{\partial E}{\partial V} = -\frac{2}{3}\frac{E}{V} \qquad\Longrightarrow\qquad P_j = -\frac{\partial E_j}{\partial V} = +\frac{2}{3}\frac{E_j}{V} > 0$$

Every state pushes outward: its energy falls if the box grows. This is the reason a member "wants" a bigger volume. The applied pressure $P$ will push back (§11, §13).

## 5.3 The number i is only a name tag

"State $i = 1$ at $V = 1$" and "state $i = 1$ at $V = 2$" have the same quantum numbers but **different energies** ($4\varepsilon$ and $2.5\varepsilon$ in the toy). So $i$ is a name tag for a set of quantum numbers. The energy needs both labels: $E_i(N,V)$.

---

<a name="6"></a>

# 6. The occupation table n_Vi

**Definition.** $n_{Vi}$ is the number of **members** that have volume $V$ **and** are in state $i$. It counts boxes, not molecules and not volumes. A full set of these numbers is a **table**: rows are volumes, columns are states.

**Toy example** (used throughout): $\eta = 10$ members, allowed volumes $V = 1, 2, 3$ (in some unit), two states $i = 1, 2$, energies from the rounded columns of §5.2.

![The toy NPT ensemble: 10 members sorted by volume and state](figures/fig43_npt_occupation_levels.png)

As a table:

| | $i = 1$ | $i = 2$ | members with this $V$ (row sum) |
|---|---|---|---|
| $V = 1$ | $n_{11} = 2$ | $n_{12} = 1$ | 3 |
| $V = 2$ | $n_{21} = 3$ | $n_{22} = 1$ | 4 |
| $V = 3$ | $n_{31} = 2$ | $n_{32} = 1$ | 3 |

**Four different counts. Keep them apart.**

| Count | Meaning | Toy value |
|---|---|---|
| $n_{Vi}$ | members in one cell (volume $V$, state $i$) | e.g. $n_{21} = 3$ |
| $\sum_i n_{Vi}$ | members with volume $V$, any state (row sum) | 3, 4, 3 |
| $N$ | molecules in each member (same everywhere) | not needed for the toy |
| $\eta$ | all members | 10 |

**Row sums mean something; column sums do not.** A row collects all members with one volume, which is an NVT ensemble at that volume (§4). A column collects members in "state 1" at **different** volumes, which have different energies ($4\varepsilon$, $2.5\varepsilon$, $2\varepsilon$), so adding them up has no use.

---

<a name="7"></a>

# 7. The three constraints

The supersystem is isolated (§4), so three things are fixed. For every table that can occur:

**(7.1) Number of members** (members cannot appear or disappear):

$$\sum_V\sum_i n_{Vi} = \eta$$

**(7.2) Total energy** (the outer box is insulating):

$$\sum_V\sum_i n_{Vi}\,E_i(N,V) = E_T$$

**(7.3) Total volume** (the outer box is rigid). **This one is new**:

$$\sum_V\sum_i n_{Vi}\,V = \mathcal V$$

Each term is "number of members in the cell" × "the cell's energy" (or volume). The sums run over **every cell**.

## 7.1 Worked example (the toy table)

**(7.1):** $2 + 1 + 3 + 1 + 2 + 1 = 10 = \eta$ ✓

**(7.2):**

- $V = 1$: $2(4\varepsilon) + 1(8\varepsilon) = 16\varepsilon$
- $V = 2$: $3(2.5\varepsilon) + 1(5\varepsilon) = 12.5\varepsilon$
- $V = 3$: $2(2\varepsilon) + 1(4\varepsilon) = 8\varepsilon$
- $E_T = 16 + 12.5 + 8 = 36.5\varepsilon$

**(7.3):**

- $V = 1$: 3 members × 1 = 3
- $V = 2$: 4 members × 2 = 8
- $V = 3$: 3 members × 3 = 9
- $\mathcal V = 3 + 8 + 9 = 20$ units

Any rearrangement of the members is allowed only if all three totals stay at 10, $36.5\varepsilon$ and 20.

## 7.2 One member shrinks: what changes

A member at $(V = 3, i = 1)$ shrinks to $V = 2$ and stays in state 1.

- $\mathcal V$ changes by $2 - 3 = -1$.
- $E_T$ changes by $2.5\varepsilon - 2\varepsilon = +0.5\varepsilon$ (the same state sits higher in the smaller box).
- On its own this move is **not allowed**: both totals changed. Some other member must make the opposite change at the same moment, gaining 1 unit of volume and losing $0.5\varepsilon$. In the real supersystem this is just what happens: when one wall slides, one neighbour shrinks and the other grows.

## 7.3 Side by side with μVT

| | μVT | NPT |
|---|---|---|
| labels of a cell | $(N, i)$ | $(V, i)$ |
| energy of a cell | $E_i(N, V)$, with $V$ the same for all | $E_i(N, V)$, with $N$ the same for all |
| third constraint | $\sum\sum n_{Ni}\,N = \mathcal N$ | $\sum\sum n_{Vi}\,V = \mathcal V$ |

$V$ has taken over the role that $N$ played.

---

<a name="8"></a>

# 8. Counting arrangements Ω

**What we're trying to do.** Many different tables obey the three constraints. We want the one that is most likely. The supersystem is isolated, so (by the postulate of equal a priori probabilities) every **arrangement** of the members that obeys the constraints is equally likely. A table that can be made in more ways is therefore more likely.

**Members are distinguishable.** Each member is a big, separate copy of the system, so we can paint a number on each one: member 1, member 2, …, member $\eta$.

**Counting.**

1. Line the $\eta$ members up in every possible order: $\eta!$ orders.
2. Fill the cells in that order: the first $n_{11}$ members go into cell $(1,1)$, the next $n_{12}$ into cell $(1,2)$, and so on.
3. Reordering the members **inside** one cell gives the same arrangement. A cell with $n_{Vi}$ members has $n_{Vi}!$ internal orders, so divide by $n_{Vi}!$ for every cell. An empty cell gives $0! = 1$.

$$\Omega = \frac{\eta!}{\displaystyle\prod_V\prod_i n_{Vi}!}$$

**Toy example:**

$$\Omega = \frac{10!}{2!\,1!\,3!\,1!\,2!\,1!} = \frac{3\,628\,800}{2\times1\times6\times1\times2\times1} = \frac{3\,628\,800}{24} = 151\,200$$

**One table takes over.** For a huge ensemble ($\eta \to \infty$) the table with the largest $\Omega$ is overwhelmingly more likely than any noticeably different table. This is the same "$n^*$ dominance" shown in the NVT file. So we look for the table $n^*_{Vi}$ that makes $\Omega$ as large as possible while obeying (7.1)–(7.3). Because $\ln$ always increases with its argument, maximising $\ln\Omega$ gives the same table and is easier.

---

<a name="9"></a>

# 9. ln Ω and Stirling

**1. Take the logarithm.** The log of a quotient is a difference, and the log of a product is a sum:

$$\ln\Omega = \ln\eta! - \sum_V\sum_i \ln n_{Vi}!$$

**2. Stirling's approximation** for large $x$:

$$\ln x! \approx x\ln x - x$$

Apply it to $\ln\eta!$ and to every $\ln n_{Vi}!$:

$$\ln\Omega \approx (\eta\ln\eta - \eta) - \sum_V\sum_i\left(n_{Vi}\ln n_{Vi} - n_{Vi}\right)$$

**3. Open the bracket:**

$$\ln\Omega = \eta\ln\eta - \eta - \sum_V\sum_i n_{Vi}\ln n_{Vi} + \sum_V\sum_i n_{Vi}$$

**4. Use constraint (7.1),** $\sum_V\sum_i n_{Vi} = \eta$. The $-\eta$ and $+\eta$ cancel:

$$\boxed{\;\ln\Omega = \eta\ln\eta - \sum_V\sum_i n_{Vi}\ln n_{Vi}\;}$$

(Stirling is poor for numbers as small as the toy's, but it becomes exact as $\eta \to \infty$, which is the case we need.)

---

<a name="10"></a>

# 10. Lagrange multipliers: three constraints, three multipliers

## 10.1 A new summation letter V′

We will differentiate with respect to **one particular cell**, which we call $(V, j)$. Inside the sums, the letter is only a placeholder that runs over all values, and any letter gives the same sum. If the sums also used $V$, one symbol would mean both "every row" and "the one chosen row". So the sums run over $V'$ (rows) and $i$ (columns), and $(V, j)$ is kept for the chosen cell. $V'$ means the same thing as $V$: a volume.

## 10.2 The function to maximise

Subtract one bracket per constraint, each multiplied by an unknown constant (a **Lagrange multiplier**):

- $\alpha$ goes with "number of members fixed" (7.1),
- $\beta$ goes with "total energy fixed" (7.2),
- $\gamma$ goes with "total volume fixed" (7.3). **This one is new.**

$$
\begin{aligned}
u = {}& \eta\ln\eta - \sum_{V'}\sum_{i} n_{V'i}\ln n_{V'i} \\
&- \alpha\Big(\sum_{V'}\sum_{i} n_{V'i} - \eta\Big) \\
&- \beta\Big(\sum_{V'}\sum_{i} n_{V'i}\,E_i(N,V') - E_T\Big) \\
&- \gamma\Big(\sum_{V'}\sum_{i} n_{V'i}\,V' - \mathcal V\Big)
\end{aligned}
$$

For any allowed table each bracket is zero, so $u = \ln\Omega$ there. Lagrange's method says that at the constrained maximum, $\partial u/\partial n_{Vj} = 0$ for **every** cell, with the multipliers chosen so the constraints hold.

## 10.3 Differentiate with respect to one cell n_Vj

In every sum, only the term of that one cell contains $n_{Vj}$. All other cells are different variables and give 0.

| Term | $\partial/\partial n_{Vj}$ |
|---|---|
| $\eta\ln\eta$ | $0$ ($\eta$ is a fixed number) |
| $-\sum\sum n_{V'i}\ln n_{V'i}$ | $-(\ln n_{Vj} + 1)$ |
| $-\alpha(\dots)$ | $-\alpha$ |
| $-\beta(\dots)$ | $-\beta E_j(N,V)$ |
| $-\gamma(\dots)$ | $-\gamma V$ |

**The second row, by the product rule:**

$$\frac{d}{dn}\big(n\ln n\big) = 1\cdot\ln n + n\cdot\frac1n = \ln n + 1$$

**Why $-\gamma V$ and not $-\gamma$.** Write the $\gamma$-sum out for the toy table (rows $V' = 1,2,3$, columns $i = 1,2$):

$$\sum_{V'}\sum_{i} n_{V'i}\,V' = n_{11}\cdot1 + n_{12}\cdot1 + n_{21}\cdot2 + n_{22}\cdot2 + n_{31}\cdot3 + n_{32}\cdot3$$

$$\frac{\partial}{\partial n_{32}}\Big(\dots + \underbrace{n_{32}\cdot 3}_{\text{only this term}}\Big) = 3 = V$$

In the $\alpha$-sum each cell is multiplied by 1, so the derivative is 1. In the $\gamma$-sum each cell is multiplied by its own volume, so the derivative picks out the chosen cell's volume $V$. In the same way the $\beta$-sum picks out the chosen cell's energy $E_j(N,V)$.

## 10.4 The most probable table

Set the total derivative to zero:

$$-\ln n_{Vj} - 1 - \alpha - \beta E_j(N,V) - \gamma V = 0$$

Move everything except the log to the right:

$$\ln n^*_{Vj} = -(1 + \alpha) - \beta E_j(N,V) - \gamma V$$

Take the exponential of both sides and write $\alpha' \equiv 1 + \alpha$:

$$\boxed{\;n^*_{Vj} = e^{-\alpha'}\,e^{-\beta E_j(N,V)}\,e^{-\gamma V}\;}$$

| factor | comes from | does |
|---|---|---|
| $e^{-\alpha'}$ | $\eta$ fixed (7.1) | the same for every cell |
| $e^{-\beta E_j(N,V)}$ | $E_T$ fixed (7.2) | falls with the cell's energy |
| $e^{-\gamma V}$ | $\mathcal V$ fixed (7.3), **new** | falls with the cell's volume (if $\gamma > 0$) |

---

<a name="11"></a>

# 11. Normalising: the total weight D and p_Vj

**Weights.** Give each cell the unnormalised weight

$$w_{Vj} = e^{-\beta E_j(N,V)}\,e^{-\gamma V}$$

The weights say which cells are more likely relative to each other, but they do not add up to 1, so they are not probabilities yet.

**The total weight $D$** of every cell of the table:

$$D \equiv \sum_{V'}\sum_{i} w_{V'i} = \sum_{V'}\sum_{i} e^{-\beta E_i(N,V')}\,e^{-\gamma V'}$$

**Eliminating $\alpha'$.** Add $n^*_{Vj} = e^{-\alpha'}w_{Vj}$ over all cells and use (7.1):

$$\sum_V\sum_j n^*_{Vj} = e^{-\alpha'}\sum_V\sum_j w_{Vj} = e^{-\alpha'}\,D = \eta \qquad\Longrightarrow\qquad e^{-\alpha'} = \frac{\eta}{D}$$

**The probability of a cell:**

$$p_{Vj} = \frac{n^*_{Vj}}{\eta} = \frac{(\eta/D)\,w_{Vj}}{\eta} = \frac{w_{Vj}}{D} = \frac{e^{-\beta E_j(N,V)}\,e^{-\gamma V}}{\displaystyle\sum_{V'}\sum_{i} e^{-\beta E_i(N,V')}\,e^{-\gamma V'}}$$

and $\sum_V\sum_j p_{Vj} = D/D = 1$ ✓.

**$D$ added row by row.** Along row $V'$, the factor $e^{-\gamma V'}$ is the same for every state $i$, so it comes out of the inner sum:

$$D = \sum_{V'} e^{-\gamma V'}\left(\sum_i e^{-\beta E_i(N,V')}\right) = \sum_{V'} e^{-\gamma V'}\,Q(N,V',T)$$

where $Q(N,V',T) \equiv \sum_i e^{-\beta E_i(N,V')}$ is the NVT partition function of a box of volume $V'$ (once we know $\beta = 1/kT$, §12). **Each row of the table is an NVT ensemble, and $D$ adds the rows with weights $e^{-\gamma V'}$.**

**The probability of a volume, in any state.** Add $p_{Vj}$ along row $V$:

$$\mathcal P(V) = \sum_j p_{Vj} = \frac{e^{-\gamma V}\sum_j e^{-\beta E_j(N,V)}}{D} = \frac{e^{-\gamma V}\,Q(N,V,T)}{D}$$

**Toy numbers.** Take $\beta\varepsilon = 0.5$ and $\gamma = 0.5$ per volume unit (made-up values, just to see the formula work):

| Cell $(V, j)$ | $E$ | $w = e^{-\beta E}\,e^{-\gamma V}$ | $p_{Vj} = w/D$ |
|---|---|---|---|
| (1, 1) | $4\varepsilon$ | $e^{-2.0}\,e^{-0.5} = e^{-2.5} = 0.0821$ | 0.241 |
| (1, 2) | $8\varepsilon$ | $e^{-4.0}\,e^{-0.5} = e^{-4.5} = 0.0111$ | 0.033 |
| (2, 1) | $2.5\varepsilon$ | $e^{-1.25}\,e^{-1.0} = e^{-2.25} = 0.1054$ | 0.309 |
| (2, 2) | $5\varepsilon$ | $e^{-2.5}\,e^{-1.0} = e^{-3.5} = 0.0302$ | 0.089 |
| (3, 1) | $2\varepsilon$ | $e^{-1.0}\,e^{-1.5} = e^{-2.5} = 0.0821$ | 0.241 |
| (3, 2) | $4\varepsilon$ | $e^{-2.0}\,e^{-1.5} = e^{-3.5} = 0.0302$ | 0.089 |
| **Sum** | | $D = 0.3411$ | **1.000** |

Adding the two states at each volume: $\mathcal P(1) = 0.241 + 0.033 = 0.27$, $\mathcal P(2) = 0.309 + 0.089 = 0.40$, $\mathcal P(3) = 0.241 + 0.089 = 0.33$.

![Toy NPT ensemble: probability of each volume for two values of γ](figures/fig44_npt_toy_volume_probability.png)

**Two factors compete.**

- A **bigger** box lowers the energy levels (§5.2), which **raises** $e^{-\beta E}$.
- A **bigger** box is penalised by $e^{-\gamma V}$.

At $\gamma = 0.5$ the middle volume wins. Raising $\gamma$ to 1.0 makes the penalty heavier and moves the members to smaller volumes: $\mathcal P(V) = 0.43, 0.38, 0.19$. Since $\gamma$ will turn out to be $P/kT$ (§13), a larger $\gamma$ means a higher pressure. Squeezing harder makes the system smaller, as it should.

---

<a name="12"></a>

# 12. What is β? Slicing the ensemble at one volume

Pick only the members that have one particular volume $V$ (one row of the table, §4). The probability that such a member is in state $j$ is the **conditional probability**:

$$p(j\mid V) = \frac{p_{Vj}}{\mathcal P(V)} = \frac{e^{-\beta E_j(N,V)}\,e^{-\gamma V}/D}{e^{-\gamma V}\,Q(N,V,T)/D}$$

The $e^{-\gamma V}$ and the $D$ cancel:

$$p(j\mid V) = \frac{e^{-\beta E_j(N,V)}}{\displaystyle\sum_i e^{-\beta E_i(N,V)}}$$

This is exactly the canonical distribution of the NVT notes (Eq. 1.29 form), with the same multiplier $\beta$ attached to the same energy constraint. In NVT that multiplier was identified as $\beta = 1/kT$ (Eqs. 1.41–1.42, via the ideal-gas pressure). So here too

$$\boxed{\;\beta = \frac{1}{kT}\;}$$

A general proof that does not lean on NVT is in §16, step 7.

---

<a name="13"></a>

# 13. What is γ? The ideal-gas route to γ = βP

**The goal.** $\gamma$ came out of §10 as a bare multiplier, just as $\beta$ did in NVT. The NVT notes found the meaning of $\beta$ by computing something for the ideal gas and comparing with a known result. We do the same: compute the average volume $\langle V\rangle$ for the ideal gas and compare with $PV = NkT$.

## 13.1 P(V) for the ideal gas

From §11:

$$\mathcal P(V) = \frac{e^{-\gamma V}\,Q(N,V,T)}{\displaystyle\sum_{V'} e^{-\gamma V'}\,Q(N,V',T)}$$

For $N$ ideal-gas molecules the NVT file gave $q = V/\Lambda^3$ and $Q = q^N/N!$, so

$$Q(N,V,T) = \frac{V^N}{N!\,\Lambda^{3N}}$$

Substitute:

$$\mathcal P(V) = \frac{e^{-\gamma V}\,V^N/(N!\Lambda^{3N})}{\displaystyle\sum_{V'} e^{-\gamma V'}\,V'^N/(N!\Lambda^{3N})}$$

$N!$ and $\Lambda^{3N}$ do not depend on the volume, so they are the same in every term of the bottom sum and cancel against the top:

$$\mathcal P(V) = \frac{V^N\,e^{-\gamma V}}{\displaystyle\sum_{V'} V'^N\,e^{-\gamma V'}}$$

- **$V^N$** comes from the room the molecules have: each of the $N$ molecules can be anywhere in a volume $V$. More volume means more states, so this factor pushes $V$ **up**.
- **$e^{-\gamma V}$** is the penalty from §10. It pushes $V$ **down**.

![Ideal gas, N = 5: V^N rises, e^(−γV) falls, and their product peaks](figures/fig45_npt_room_vs_penalty.png)

## 13.2 From a sum to an integral

The ladder step $\delta V$ (§5.1) is tiny. A sum over slots of width $\delta V$ is an area divided by the width of each strip:

$$\sum_{V'} f(V') \approx \frac{1}{\delta V}\int_0^\infty f(V')\,dV'$$

The probability that the volume lies between $V$ and $V + dV$ is $\mathcal P(V)$ times the number of slots in that interval, $dV/\delta V$:

$$\mathcal P(V)\,\frac{dV}{\delta V} = \frac{V^N e^{-\gamma V}\,dV/\delta V}{\dfrac{1}{\delta V}\displaystyle\int_0^\infty V'^N e^{-\gamma V'}\,dV'}$$

The $1/\delta V$ appears on the top and on the bottom and cancels, so the result does not depend on the ladder. The **probability density** of the volume is

$$p(V) = \frac{V^N e^{-\gamma V}}{I_N}, \qquad I_N \equiv \int_0^\infty V^N e^{-\gamma V}\,dV$$

## 13.3 Evaluating I_N, one step at a time

**N = 0:**

$$I_0 = \int_0^\infty e^{-\gamma V}\,dV = \Big[-\frac{e^{-\gamma V}}{\gamma}\Big]_0^\infty = 0 - \left(-\frac{1}{\gamma}\right) = \frac{1}{\gamma}$$

**General N, integration by parts.** The rule is $\int u\,dv = [uv] - \int v\,du$. Choose

$$u = V^N \;\Rightarrow\; du = N V^{N-1}\,dV, \qquad dv = e^{-\gamma V}dV \;\Rightarrow\; v = -\frac{e^{-\gamma V}}{\gamma}$$

Then

$$I_N = \Big[-\frac{V^N e^{-\gamma V}}{\gamma}\Big]_0^\infty - \int_0^\infty\left(-\frac{e^{-\gamma V}}{\gamma}\right) N V^{N-1}\,dV$$

- The bracket is zero at both ends: at $V = 0$ because $V^N = 0$ (for $N \ge 1$), and at $V = \infty$ because $e^{-\gamma V}$ goes to zero faster than $V^N$ grows.
- The two minus signs in the second term make a plus, and $N/\gamma$ is a constant that comes out of the integral.

$$I_N = 0 + \frac{N}{\gamma}\int_0^\infty V^{N-1}e^{-\gamma V}\,dV = \frac{N}{\gamma}\,I_{N-1}$$

**Chain the steps together.** Each step down in $N$ brings out one factor $(\text{current }N)/\gamma$:

$$I_N = \frac{N}{\gamma}\,I_{N-1} = \frac{N}{\gamma}\cdot\frac{N-1}{\gamma}\,I_{N-2} = \cdots = \frac{N}{\gamma}\cdot\frac{N-1}{\gamma}\cdots\frac{1}{\gamma}\cdot I_0$$

The top multiplies to $N!$; there are $N$ factors of $1/\gamma$; and $I_0 = 1/\gamma$ gives one more:

$$\boxed{\;I_N = \frac{N!}{\gamma^{N}}\cdot\frac{1}{\gamma} = \frac{N!}{\gamma^{N+1}}\;}$$

Check with $N = 1$: $I_1 = \frac{1}{\gamma}I_0 = \frac{1}{\gamma^2} = \frac{1!}{\gamma^2}$ ✓.

## 13.4 The average volume

$$\langle V\rangle = \int_0^\infty V\,p(V)\,dV = \frac{1}{I_N}\int_0^\infty V\cdot V^N e^{-\gamma V}\,dV = \frac{I_{N+1}}{I_N}$$

Multiplying by $V$ turned $V^N$ into $V^{N+1}$, so the top is $I_{N+1}$. Using the boxed result for both:

$$\langle V\rangle = \frac{(N+1)!/\gamma^{N+2}}{N!/\gamma^{N+1}} = \frac{(N+1)!}{N!}\cdot\frac{\gamma^{N+1}}{\gamma^{N+2}} = (N+1)\cdot\frac{1}{\gamma} = \frac{N+1}{\gamma}$$

For large $N$, $N + 1 \approx N$:

$$\langle V\rangle \approx \frac{N}{\gamma}$$

(The **most probable** volume is at the peak of $V^N e^{-\gamma V}$. Setting $\frac{d}{dV}\big(N\ln V - \gamma V\big) = \frac{N}{V} - \gamma = 0$ gives $V_\text{peak} = N/\gamma$, the same for large $N$.)

## 13.5 Matching with the ideal-gas law

Thermodynamics says $P\langle V\rangle = NkT$, so

$$\langle V\rangle = \frac{NkT}{P}$$

Set the two expressions for $\langle V\rangle$ equal:

$$\frac{N}{\gamma} = \frac{NkT}{P} \qquad\Longrightarrow\qquad \boxed{\;\gamma = \frac{P}{kT} = \beta P\;}$$

**Numerical check (argon, 300 K, 1 bar).** $kT = 1.381\times10^{-23} \times 300 = 4.142\times10^{-21}$ J.

$$\gamma = \frac{P}{kT} = \frac{1.0\times10^{5}}{4.142\times10^{-21}} = 2.414\times10^{25}\ \text{m}^{-3} = 2.414\times10^{7}\ \text{per }\mu\text{m}^3$$

With $N = 2.4\times10^{7}$ molecules, $\langle V\rangle = N/\gamma = 2.4\times10^7 / 2.414\times10^7 = 0.994\ \mu\text{m}^3$, sample A of §3.4 ✓. At 2 bar, $\gamma$ doubles to $4.83\times10^{7}$ per μm³ and $\langle V\rangle$ halves to $0.497\ \mu\text{m}^3$.

## 13.6 The result

Put $\beta = 1/kT$ and $\gamma = \beta P$ into §11:

$$\boxed{\;p_{Vj} = \frac{e^{-\beta E_j(N,V)}\;e^{-\beta PV}}{\displaystyle\sum_{V'}\sum_{i} e^{-\beta E_i(N,V')}\;e^{-\beta PV'}}\;}$$

**What it says.** The weight is $e^{-\beta(E_j + PV)}$. A member "pays" energy $E_j$ to be in state $j$, plus $PV$ for the room it occupies, which is the work needed to push the surroundings back by $V$ (for the cylinder, the potential energy of the weight, §2).

**The three multipliers so far:**

| constraint | multiplier | value |
|---|---|---|
| total energy fixed | $\beta$ | $1/kT$ |
| total molecules fixed (μVT) | $\gamma_{\mu VT}$ | $-\mu/kT$ |
| total volume fixed (NPT) | $\gamma$ | $+P/kT$ |

---

<a name="14"></a>

# 14. The isothermal–isobaric partition function Δ

## 14.1 Definition

The denominator of §13.6 is the **isothermal–isobaric partition function**:

$$\boxed{\;\Delta(N,P,T) \equiv \sum_V\sum_j e^{-\beta E_j(N,V)}\,e^{-\beta PV} = \sum_V Q(N,V,T)\,e^{-\beta PV}\;}$$

The second form follows exactly as for $D$ in §11 (take $e^{-\beta PV}$ out of each row). So

$$p_{Vj} = \frac{e^{-\beta E_j(N,V)}\,e^{-\beta PV}}{\Delta}, \qquad \mathcal P(V) = \frac{Q(N,V,T)\,e^{-\beta PV}}{\Delta}$$

**Δ is built from NVT partition functions:** one $Q$ per volume, each multiplied by $e^{-\beta PV}$. With the toy numbers ($\beta\varepsilon = 0.5$, $\beta P = 0.5$ per volume unit):

![Δ built row by row from Q(N,V,T)](figures/fig47_npt_delta_from_Q.png)

| $V$ | $Q(N,V,T)$ | $e^{-\beta PV}$ | row weight |
|---|---|---|---|
| 1 | $e^{-2} + e^{-4} = 0.1353 + 0.0183 = 0.154$ | $e^{-0.5} = 0.607$ | 0.093 |
| 2 | $e^{-1.25} + e^{-2.5} = 0.2865 + 0.0821 = 0.369$ | $e^{-1.0} = 0.368$ | 0.136 |
| 3 | $e^{-1} + e^{-2} = 0.3679 + 0.1353 = 0.503$ | $e^{-1.5} = 0.223$ | 0.112 |
| | | **Δ** | **0.341** (= $D$ of §11 ✓) |

$Q$ grows with $V$ (levels drop, more room), and $e^{-\beta PV}$ shrinks with $V$.

## 14.2 The continuous form and V₀

When the ladder step is made small, $\sum_V \to \frac{1}{\delta V}\int dV$ (§13.2). Write $V_0$ for that fixed reference volume:

$$\boxed{\;\Delta(N,P,T) = \frac{1}{V_0}\int_0^\infty dV\;Q(N,V,T)\,e^{-\beta PV}\;}$$

- $V_0$ makes $\Delta$ dimensionless ($dV/V_0$ is a pure number).
- Its value does not matter for anything physical. In $G = -kT\ln\Delta$ (§16) it only adds the constant $kT\ln V_0$, a term that does not grow with $N$. §19.6 shows it is negligible.

The **probability density** of the volume is

$$p(V) = \frac{Q(N,V,T)\,e^{-\beta PV}}{V_0\,\Delta}$$

Check that it integrates to 1:

$$\int_0^\infty p(V)\,dV = \frac{1}{V_0\Delta}\int_0^\infty Q\,e^{-\beta PV}\,dV = \frac{V_0\Delta}{V_0\Delta} = 1 \;✓$$

## 14.3 Δ is a Laplace transform of Q

The Laplace transform of a function $f(V)$ is $\int_0^\infty f(V)\,e^{-sV}\,dV$. So $\Delta$ is (up to $1/V_0$) the Laplace transform of $Q$ in the volume, evaluated at $s = \beta P$. The same pattern links every pair of ensembles:

| from | to | release | weight | result |
|---|---|---|---|---|
| NVE: $\Omega(N,V,E)$ | NVT | $E$ | $e^{-\beta E}$ | $Q = \sum_E \Omega(N,V,E)\,e^{-\beta E}$ |
| NVT: $Q(N,V,T)$ | NPT | $V$ | $e^{-\beta PV}$ | $\Delta = \sum_V Q(N,V,T)\,e^{-\beta PV}$ |
| NVT: $Q(N,V,T)$ | μVT | $N$ | $e^{+\beta\mu N}$ | $\Xi = \sum_N Q(N,V,T)\,e^{\beta\mu N}$ |

Release a fixed amount, weight it by $e^{-(\text{its partner condition})\times(\text{amount})/kT}$, and add up. (For $N$ the partner is $-\mu$, which is why the sign flips.)

## 14.4 The classical (phase-space) form

For a classical system of $N$ identical atoms with Hamiltonian $H = K(\mathbf p) + U(\mathbf r^N)$ (kinetic plus potential energy),

$$Q(N,V,T) = \frac{1}{N!\,h^{3N}}\int d\mathbf p^N\int_V d\mathbf r^N\,e^{-\beta H}$$

The momentum integral gives $1/\Lambda^{3N}$ (NVT file, classical $Q$), so

$$Q(N,V,T) = \frac{Z(N,V,T)}{N!\,\Lambda^{3N}}, \qquad Z(N,V,T) \equiv \int_V d\mathbf r^N\,e^{-\beta U(\mathbf r^N)}$$

where $Z$ is the **configurational integral**. Then

$$\Delta(N,P,T) = \frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty dV\,e^{-\beta PV}\,Z(N,V,T)$$

For the ideal gas $U = 0$, so $Z = \int_V d\mathbf r^N = V^N$, and we are back to §13.

## 14.5 Where V^N comes from: scaled coordinates

The positions in $Z$ live inside a box that changes size, which is awkward when $V$ is itself integrated over. Fix this by measuring every position as a fraction of the box side $L = V^{1/3}$:

$$\mathbf r = L\,\mathbf s, \qquad \mathbf s \in [0, 1)^3$$

For one particle, $d\mathbf r = dx\,dy\,dz = (L\,ds_x)(L\,ds_y)(L\,ds_z) = L^3\,d\mathbf s = V\,d\mathbf s$. For $N$ particles there are $N$ such factors:

$$d\mathbf r^N = V^N\,d\mathbf s^N \qquad\Longrightarrow\qquad Z(N,V,T) = V^N\int d\mathbf s^N\,e^{-\beta U(L\mathbf s^N)}$$

So

$$\Delta = \frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty dV\,V^N e^{-\beta PV}\int d\mathbf s^N\,e^{-\beta U(L\mathbf s^N)}$$

and the joint probability density of the volume and the scaled positions is

$$\pi(V, \mathbf s^N) \;\propto\; V^N\,e^{-\beta PV}\,e^{-\beta U(L\mathbf s^N)}$$

The $V^N$ is the "room" factor of §13.1, now for any interacting system. It is the key to NPT Monte Carlo (§21.2).

---

<a name="15"></a>

# 15. The thermodynamic partner of NPT: G

**What we're after.** In NVT the bridge was $A = -kT\ln Q$, because $A$ is the thermodynamic function whose **natural variables** are $N, V, T$, exactly what NVT holds fixed. For NPT we need the function whose natural variables are $N, P, T$.

| ensemble | fixed | thermodynamic partner | bridge |
|---|---|---|---|
| canonical | $N, V, T$ | $A(N,V,T)$ | $A = -kT\ln Q$ (Eq. 1.49) |
| grand | $\mu, V, T$ | $PV(\mu,V,T)$ | $PV = kT\ln\Xi$ (Eq. 1.98) |
| isothermal–isobaric | $N, P, T$ | $G(N,P,T)$ | $G = -kT\ln\Delta$ (§16) |

**Definition.** With the enthalpy $H \equiv E + PV$:

$$G \equiv A + PV = E - TS + PV = H - TS$$

**Its differential.** Start from the NVT result

$$dA = -S\,dT - P\,dV + \mu\,dN$$

Then $dG = dA + d(PV)$, and the product rule gives $d(PV) = P\,dV + V\,dP$:

$$dG = -S\,dT - P\,dV + \mu\,dN + P\,dV + V\,dP$$

The $-P\,dV$ and $+P\,dV$ cancel:

$$\boxed{\;dG = -S\,dT + V\,dP + \mu\,dN\;}$$

Only $dT$, $dP$ and $dN$ appear, so $G$ is the natural function of exactly the variables NPT holds fixed. Each coefficient is a partial derivative:

$$S = -\left(\frac{\partial G}{\partial T}\right)_{P,N}, \qquad V = \left(\frac{\partial G}{\partial P}\right)_{T,N}, \qquad \mu = \left(\frac{\partial G}{\partial N}\right)_{T,P}$$

For one component, $G = \mu N$ (Euler relation, §3.5).

---

<a name="16"></a>

# 16. Entropy and G = −kT ln Δ

**Goal.** Connect $\Delta$ to $G$ in the same way NVT connected $Q$ to $A$ and μVT connected $\Xi$ to $PV$: compute the entropy two ways and compare.

**1. The entropy of the ensemble.** The same Gibbs formula as NVT, now summed over every cell:

$$S = -k\sum_V\sum_j p_{Vj}\ln p_{Vj}$$

**2. Take the log of $p_{Vj}$** (§13.6, §14.1). The log of a product is a sum and the log of a quotient is a difference:

$$\ln p_{Vj} = -\beta E_j(N,V) - \beta PV - \ln\Delta$$

**3. Substitute:**

$$S = -k\sum_V\sum_j p_{Vj}\big(-\beta E_j - \beta PV - \ln\Delta\big)$$

$$S = k\beta\sum_V\sum_j p_{Vj}E_j + k\beta P\sum_V\sum_j p_{Vj}V + k\ln\Delta\sum_V\sum_j p_{Vj}$$

**4. Recognise the sums:** $\sum\sum p_{Vj}E_j = \langle E\rangle$, $\sum\sum p_{Vj}V = \langle V\rangle$, $\sum\sum p_{Vj} = 1$, and $k\beta = 1/T$:

$$S = \frac{\langle E\rangle}{T} + \frac{P\langle V\rangle}{T} + k\ln\Delta$$

**5. Thermodynamics.** From $G = E - TS + PV$, move $TS$ to one side and divide by $T$:

$$TS = E + PV - G \qquad\Longrightarrow\qquad S = \frac{E}{T} + \frac{PV}{T} - \frac{G}{T}$$

**6. Compare steps 4 and 5.** The first two terms match ($E \equiv \langle E\rangle$, $V \equiv \langle V\rangle$), so the last terms must match too:

$$-\frac{G}{T} = k\ln\Delta \qquad\Longrightarrow\qquad \boxed{\;G = -kT\ln\Delta(N,P,T)\;}$$

the NPT version of $A = -kT\ln Q$.

**7. A general proof that $\beta = 1/kT$ and $\gamma = \beta P$** (for any system, no ideal gas needed). Redo steps 1–4 with $\beta$ and $\gamma$ still unknown, using $p_{Vj} = e^{-\beta E_j}e^{-\gamma V}/D$ from §11:

$$\frac{S}{k} = \beta\langle E\rangle + \gamma\langle V\rangle + \ln D$$

$D$ depends on $\beta$ and $\gamma$ (and $N$). Its derivatives:

$$\frac{\partial D}{\partial\beta} = \sum\sum(-E_j)\,e^{-\beta E_j - \gamma V} = -D\langle E\rangle \;\Rightarrow\; \frac{\partial\ln D}{\partial\beta} = -\langle E\rangle, \qquad\text{likewise}\quad \frac{\partial\ln D}{\partial\gamma} = -\langle V\rangle$$

Now change the state a little (at fixed $N$). By the product rule:

$$d\!\left(\frac{S}{k}\right) = \beta\,d\langle E\rangle + \langle E\rangle\,d\beta + \gamma\,d\langle V\rangle + \langle V\rangle\,d\gamma + \frac{\partial\ln D}{\partial\beta}d\beta + \frac{\partial\ln D}{\partial\gamma}d\gamma$$

$$= \beta\,d\langle E\rangle + \gamma\,d\langle V\rangle + \langle E\rangle\,d\beta + \langle V\rangle\,d\gamma - \langle E\rangle\,d\beta - \langle V\rangle\,d\gamma = \beta\,d\langle E\rangle + \gamma\,d\langle V\rangle$$

Thermodynamics at fixed $N$: $dE = T\,dS - P\,dV$, so $dS = \frac{1}{T}dE + \frac{P}{T}dV$. Since $E$ and $V$ can be changed independently, the coefficients must match:

$$k\beta = \frac1T \;\Rightarrow\; \beta = \frac{1}{kT}, \qquad k\gamma = \frac{P}{T} \;\Rightarrow\; \gamma = \frac{P}{kT} = \beta P$$

This confirms §12 and §13 for any system.

---

<a name="17"></a>

# 17. Everything else from Δ: ⟨V⟩, S, μ, ⟨H⟩, ⟨E⟩

Combine $dG = -S\,dT + V\,dP + \mu\,dN$ (§15) with $G = -kT\ln\Delta$ (§16).

## 17.1 The average volume

$$\langle V\rangle = \left(\frac{\partial G}{\partial P}\right)_{T,N} = \boxed{-kT\left(\frac{\partial\ln\Delta}{\partial P}\right)_{T,N}}$$

**Check directly from the sum.** $\Delta = \sum\sum e^{-\beta E_j}e^{-\beta PV}$, and only $e^{-\beta PV}$ depends on $P$:

$$\frac{\partial\Delta}{\partial P} = \sum_V\sum_j(-\beta V)\,e^{-\beta E_j}e^{-\beta PV} = -\beta\,\Delta\,\langle V\rangle \qquad\Longrightarrow\qquad \frac{\partial\ln\Delta}{\partial P} = -\beta\langle V\rangle$$

Multiply by $-kT$: $\langle V\rangle = -kT\,\partial\ln\Delta/\partial P$ ✓.

## 17.2 The entropy

$$S = -\left(\frac{\partial G}{\partial T}\right)_{P,N} = \frac{\partial}{\partial T}\big(kT\ln\Delta\big)_{P,N} = \boxed{k\ln\Delta + kT\left(\frac{\partial\ln\Delta}{\partial T}\right)_{P,N}}$$

(product rule on $kT \times \ln\Delta$).

## 17.3 The chemical potential

$$\mu = \left(\frac{\partial G}{\partial N}\right)_{T,P} = \boxed{-kT\left(\frac{\partial\ln\Delta}{\partial N}\right)_{T,P}}$$

## 17.4 The average enthalpy

$$\boxed{\;\langle H\rangle = \langle E\rangle + P\langle V\rangle = kT^2\left(\frac{\partial\ln\Delta}{\partial T}\right)_{P,N}\;}$$

**Derivation.** Write each term of $\Delta$ as $\exp[-(E_j + PV)/kT]$. $E_j(N,V)$, $P$ and $V$ do not depend on $T$, and

$$\frac{d}{dT}\,e^{-X/kT} = \frac{X}{kT^2}\,e^{-X/kT}$$

so

$$\frac{\partial\Delta}{\partial T} = \frac{1}{kT^2}\sum_V\sum_j(E_j + PV)\,e^{-(E_j + PV)/kT} = \frac{\Delta\,\langle E + PV\rangle}{kT^2}$$

Divide by $\Delta$ and multiply by $kT^2$: $\langle H\rangle = kT^2\,\partial\ln\Delta/\partial T$ ✓.

**Consistency check, $G = H - TS$:**

$$H - TS = kT^2\frac{\partial\ln\Delta}{\partial T} - T\left(k\ln\Delta + kT\frac{\partial\ln\Delta}{\partial T}\right) = -kT\ln\Delta = G \;✓$$

## 17.5 The average energy

$$\langle E\rangle = \langle H\rangle - P\langle V\rangle$$

> **Watch out:** in NVT, $kT^2\,\partial\ln Q/\partial T$ at fixed $V$ gives $\langle E\rangle$. In NPT, $kT^2\,\partial\ln\Delta/\partial T$ at fixed $P$ gives $\langle H\rangle$, not $\langle E\rangle$.

| Quantity | From Δ |
|---|---|
| $G$ | $-kT\ln\Delta$ |
| $\langle V\rangle$ | $-kT\,(\partial\ln\Delta/\partial P)_{T,N}$ |
| $S$ | $k\ln\Delta + kT\,(\partial\ln\Delta/\partial T)_{P,N}$ |
| $\mu$ | $-kT\,(\partial\ln\Delta/\partial N)_{T,P}$ |
| $\langle H\rangle$ | $kT^2\,(\partial\ln\Delta/\partial T)_{P,N}$ |
| $\langle E\rangle$ | $\langle H\rangle - P\langle V\rangle$ |

---

<a name="18"></a>

# 18. Fluctuations: volume (κ_T) and enthalpy (C_P)

## 18.1 Volume fluctuations and the compressibility

**1. Write $\langle V\rangle$ as a ratio:**

$$\langle V\rangle = \frac{1}{\Delta}\sum_V\sum_j V\,e^{-\beta(E_j + PV)}$$

**2. Differentiate with respect to $P$** (fixed $T$, $N$). Two pieces, by the quotient rule:

- The top: $\frac{\partial}{\partial P}\sum\sum V e^{-\beta(E_j+PV)} = \sum\sum V(-\beta V)e^{-\beta(E_j+PV)} = -\beta\,\Delta\,\langle V^2\rangle$
- The $1/\Delta$: $\frac{\partial}{\partial P}\frac{1}{\Delta} = -\frac{1}{\Delta^2}\frac{\partial\Delta}{\partial P} = -\frac{1}{\Delta^2}\big(-\beta\Delta\langle V\rangle\big) = \frac{\beta\langle V\rangle}{\Delta}$ (using §17.1)

$$\frac{\partial\langle V\rangle}{\partial P} = \frac{1}{\Delta}\big(-\beta\Delta\langle V^2\rangle\big) + \Big(\sum\sum V e^{-\beta(E_j+PV)}\Big)\frac{\beta\langle V\rangle}{\Delta} = -\beta\langle V^2\rangle + \beta\langle V\rangle\langle V\rangle$$

**3. So**

$$\sigma_V^2 \equiv \langle V^2\rangle - \langle V\rangle^2 = -kT\left(\frac{\partial\langle V\rangle}{\partial P}\right)_{T,N}$$

**4. Use the isothermal compressibility** $\kappa_T \equiv -\frac{1}{V}\left(\frac{\partial V}{\partial P}\right)_{T,N}$, so $-\partial\langle V\rangle/\partial P = \langle V\rangle\kappa_T$:

$$\boxed{\;\sigma_V^2 = kT\,\langle V\rangle\,\kappa_T\;}, \qquad \frac{\sigma_V}{\langle V\rangle} = \sqrt{\frac{kT\kappa_T}{\langle V\rangle}}$$

$\kappa_T$ is intensive and $\langle V\rangle \propto N$, so the **relative** fluctuation falls as $1/\sqrt N$.

**Stability.** A variance can never be negative, so $\kappa_T \ge 0$: squeezing a stable system never makes it bigger.

**Ideal gas.** $\langle V\rangle = (N+1)kT/P$ (§13.4 with $\gamma = P/kT$). Then $\partial\langle V\rangle/\partial P = -(N+1)kT/P^2$, and

$$\sigma_V^2 = -kT\left(-\frac{(N+1)kT}{P^2}\right) = (N+1)\left(\frac{kT}{P}\right)^2, \qquad \frac{\sigma_V}{\langle V\rangle} = \frac{\sqrt{N+1}\,kT/P}{(N+1)\,kT/P} = \frac{1}{\sqrt{N+1}}$$

For $N = 2.4\times10^7$: $\sigma_V/\langle V\rangle = 2.0\times10^{-4}$.

![The ideal-gas volume distribution narrows as 1/√(N+1)](figures/fig46_npt_volume_sharpening.png)

**Liquid water** (298 K, $\kappa_T = 4.52\times10^{-10}\ \text{Pa}^{-1}$): $kT\kappa_T = 4.116\times10^{-21} \times 4.52\times10^{-10} = 1.86\times10^{-30}\ \text{m}^3$.

| Box | $V$ | $\sigma_V/\langle V\rangle = \sqrt{kT\kappa_T/V}$ |
|---|---|---|
| 3 nm cube (a typical MD box) | $2.7\times10^{-26}\ \text{m}^3$ | $8.3\times10^{-3}$ (0.83 %) |
| 5 nm cube | $1.25\times10^{-25}\ \text{m}^3$ | $3.9\times10^{-3}$ (0.39 %) |
| 1 μm cube | $10^{-18}\ \text{m}^3$ | $1.4\times10^{-6}$ |

An MD box of water a few nm across visibly "breathes" by about a percent in volume. Read the other way, the formula gives $\kappa_T$ from a simulation: $\kappa_T = \sigma_V^2/(kT\langle V\rangle)$ (see §21.1 for a caution).

## 18.2 Enthalpy fluctuations and the heat capacity

Write $H_{Vj} \equiv E_j(N,V) + PV$, so $\Delta = \sum\sum e^{-\beta H_{Vj}}$ and

$$\langle H\rangle = \frac{1}{\Delta}\sum_V\sum_j H_{Vj}\,e^{-\beta H_{Vj}}$$

**1. Differentiate with respect to $\beta$** at fixed $P$, $N$ (same quotient-rule steps as 18.1, with $\partial\Delta/\partial\beta = -\Delta\langle H\rangle$):

$$\frac{\partial\langle H\rangle}{\partial\beta} = \frac{1}{\Delta}\big(-\Delta\langle H^2\rangle\big) - \langle H\rangle\frac{1}{\Delta}\frac{\partial\Delta}{\partial\beta} = -\langle H^2\rangle + \langle H\rangle^2$$

**2. Change to $T$.** $\beta = 1/kT$ gives $d\beta/dT = -1/(kT^2)$. By the chain rule

$$C_P \equiv \left(\frac{\partial\langle H\rangle}{\partial T}\right)_{P,N} = \frac{\partial\langle H\rangle}{\partial\beta}\cdot\frac{d\beta}{dT} = \big(-\langle H^2\rangle + \langle H\rangle^2\big)\left(-\frac{1}{kT^2}\right)$$

$$\boxed{\;\sigma_H^2 = \langle H^2\rangle - \langle H\rangle^2 = kT^2\,C_P\;}$$

the NPT twin of NVT's $\sigma_E^2 = kT^2 C_V$. (Using $C_P = (\partial H/\partial T)_P$: at fixed $P$, $dH = T\,dS$, so the heat taken in equals the change in $H$.)

**Ideal gas.** $C_P = \frac52 Nk$ (§19.4), $\langle H\rangle = \frac52 NkT$:

$$\frac{\sigma_H}{\langle H\rangle} = \frac{\sqrt{\frac52 Nk\cdot kT^2}}{\frac52 NkT} = \sqrt{\frac{2}{5N}} = 1.3\times10^{-4}\quad\text{for } N = 2.4\times10^7$$

---

<a name="19"></a>

# 19. The ideal gas, worked completely

## 19.1 Δ

Put $Q = V^N/(N!\Lambda^{3N})$ into §14.2:

$$\Delta = \frac{1}{V_0}\int_0^\infty dV\,\frac{V^N}{N!\,\Lambda^{3N}}\,e^{-\beta PV} = \frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty V^N e^{-\beta PV}\,dV$$

The integral is $I_N$ of §13.3 with $\gamma = \beta P$, that is $N!/(\beta P)^{N+1}$. The $N!$ cancels:

$$\Delta = \frac{1}{V_0\,\Lambda^{3N}\,(\beta P)^{N+1}}$$

Split $(\beta P)^{N+1} = (\beta P)\cdot(\beta P)^N$ and write $1/(\beta P) = kT/P$:

$$\boxed{\;\Delta = \frac{kT}{PV_0}\left(\frac{kT}{P\Lambda^3}\right)^{N}\;}, \qquad \ln\Delta = N\ln\frac{kT}{P\Lambda^3} + \ln\frac{kT}{PV_0}$$

## 19.2 G and μ

$$G = -kT\ln\Delta = NkT\ln\frac{P\Lambda^3}{kT} + kT\ln\frac{PV_0}{kT}$$

$$\mu = -kT\left(\frac{\partial\ln\Delta}{\partial N}\right)_{T,P} = -kT\ln\frac{kT}{P\Lambda^3} = \boxed{kT\ln\frac{P\Lambda^3}{kT}}$$

(the $V_0$ term has no $N$ in it, so it does not contribute).

**Check against μVT.** There, $\beta\mu = \ln(\langle N\rangle\Lambda^3/V)$. For an ideal gas $\langle N\rangle/V = P/kT$, so $\beta\mu = \ln(P\Lambda^3/kT)$, the same ✓.

**Argon, 300 K, 1 bar.** $m = 39.95\ \text{u}$, $\Lambda = h/\sqrt{2\pi mkT} = 1.595\times10^{-11}$ m $= 0.16$ Å, $\Lambda^3 = 4.056\times10^{-33}\ \text{m}^3$, $kT/P = 4.142\times10^{-26}\ \text{m}^3$:

$$\beta\mu = \ln\frac{P\Lambda^3}{kT} = \ln\frac{4.056\times10^{-33}}{4.142\times10^{-26}} = \ln(9.79\times10^{-8}) = -16.14$$

At 10 bar: $\beta\mu = -16.14 + \ln 10 = -16.14 + 2.30 = -13.84$.

## 19.3 ⟨V⟩

Collect the $P$-dependence of $\ln\Delta$: $\ln\Delta = -(N+1)\ln P + (\text{terms without } P)$. So

$$\frac{\partial\ln\Delta}{\partial P} = -\frac{N+1}{P}, \qquad \langle V\rangle = -kT\left(-\frac{N+1}{P}\right) = \frac{(N+1)\,kT}{P}$$

i.e. $P\langle V\rangle = (N+1)kT \approx NkT$ ✓, the same as §13.4.

## 19.4 ⟨H⟩, ⟨E⟩ and C_P

Collect the $T$-dependence. $\ln\Delta$ contains $(N+1)\ln(kT)$ and $-3N\ln\Lambda$. With $\Lambda = h/\sqrt{2\pi mkT}$, $\ln\Lambda = \text{const} - \frac12\ln T$, so $-3N\ln\Lambda = \frac{3N}{2}\ln T + \text{const}$:

$$\ln\Delta = \left(N + 1 + \frac{3N}{2}\right)\ln T + \text{const} = \left(\frac{5N}{2} + 1\right)\ln T + \text{const}$$

$$\frac{\partial\ln\Delta}{\partial T} = \frac{\frac{5N}{2} + 1}{T}$$

$$\langle H\rangle = kT^2\cdot\frac{\frac{5N}{2} + 1}{T} = \left(\frac{5N}{2} + 1\right)kT \approx \frac52 NkT$$

$$\langle E\rangle = \langle H\rangle - P\langle V\rangle = \left(\frac{5N}{2} + 1\right)kT - (N+1)kT = \frac32 NkT \;✓$$

$$C_P = \frac{\partial\langle H\rangle}{\partial T} = \left(\frac{5N}{2} + 1\right)k \approx \frac52 Nk$$

Per mole, $C_P = \frac52 R = 20.79\ \text{J mol}^{-1}\text{K}^{-1}$ and $C_P - C_V = \frac52 R - \frac32 R = R$.

## 19.5 S: the Sackur–Tetrode equation again

$$S = k\ln\Delta + kT\frac{\partial\ln\Delta}{\partial T} = k\left[N\ln\frac{kT}{P\Lambda^3} + \ln\frac{kT}{PV_0}\right] + k\left(\frac{5N}{2} + 1\right)$$

Keep only the terms that grow with $N$:

$$S \approx Nk\left[\ln\frac{kT}{P\Lambda^3} + \frac52\right]$$

This is Sackur–Tetrode, with $V/N$ written as $kT/P$.

**Argon at 298.15 K and 1 bar:** $\ln(kT/P\Lambda^3) = 16.124$, so $S/Nk = 16.124 + 2.5 = 18.624$, and the molar entropy is $18.624 \times 8.314 = 154.85\ \text{J mol}^{-1}\text{K}^{-1}$. That is the tabulated standard entropy of argon gas, 154.85 J mol⁻¹ K⁻¹.

## 19.6 How big is the V₀ term?

$G$ contains $kT\ln(PV_0/kT)$, which has no factor $N$. With $V_0 = 1\ \mu\text{m}^3$ at 300 K and 1 bar, $\ln(PV_0/kT) = \ln(2.41\times10^{7}) = 17.0$, so this term is $17\,kT$. The main term is $N|\beta\mu|\,kT = 2.4\times10^7 \times 16.1\,kT = 3.9\times10^8\,kT$. The ratio is $4\times10^{-8}$. (Choosing $V_0 = kT/P$ makes it exactly zero.) The "+1" in $N + 1$ is negligible for the same reason.

## 19.7 Checking §3: the μPT sum blows up

Try to build the "μPT partition function" by summing $\Delta$ over $N$ with weight $e^{\beta\mu N}$:

$$\Gamma \equiv \sum_{N=0}^{\infty} e^{\beta\mu N}\,\Delta(N,P,T) = \frac{kT}{PV_0}\sum_{N=0}^{\infty}\left(e^{\beta\mu}\frac{kT}{P\Lambda^3}\right)^{N} = \frac{kT}{PV_0}\sum_{N=0}^{\infty} y^N$$

with

$$y \equiv e^{\beta\mu}\,\frac{kT}{P\Lambda^3} = e^{\beta\mu}\,e^{-\beta\mu_\text{ig}(T,P)} = e^{\beta(\mu - \mu_\text{ig})}$$

where $\mu_\text{ig}(T,P) = kT\ln(P\Lambda^3/kT)$ is the gas's own chemical potential (§19.2).

- **$\mu > \mu_\text{ig}$** ($y > 1$): every term is larger than the last, and the sum is infinite. The system grows without limit.
- **$\mu < \mu_\text{ig}$** ($y < 1$): a geometric series, $\sum y^N = \frac{1}{1-y}$. The probability of $N$ is proportional to $y^N$, so

$$\langle N\rangle = \frac{\sum N y^N}{\sum y^N} = \frac{y\,\frac{d}{dy}\sum y^N}{\sum y^N} = \frac{y/(1-y)^2}{1/(1-y)} = \frac{y}{1-y}$$

| $y$ | 0.5 | 0.9 | 0.99 |
|---|---|---|---|
| $\langle N\rangle$ | 1 | 9 | 99 |

A handful of molecules, never a macroscopic system unless $y$ is tuned to within $10^{-23}$ of 1, and then the slightest change empties it or blows it up. This is §3 in mathematical form.

---

<a name="20"></a>

# 20. Why NPT and NVT agree for large N

**The question.** NVT fixes $V$; NPT lets it fluctuate. Do they give the same thermodynamics?

**1. Write Δ as an integral of an exponential:**

$$\Delta = \frac{1}{V_0}\int_0^\infty dV\,\exp\big[f(V)\big], \qquad f(V) \equiv \ln Q(N,V,T) - \beta PV$$

**2. Find the peak.** For large $N$ the integrand is a sharp spike (figure in §18.1). Its peak $V^*$ is where $f'(V) = 0$:

$$\left(\frac{\partial\ln Q}{\partial V}\right)_{N,T} - \beta P = 0 \qquad\Longrightarrow\qquad P = kT\left(\frac{\partial\ln Q}{\partial V}\right)_{N,T}\Big|_{V^*}$$

This is the NVT pressure equation (Eq. 1.48). **The most probable volume is the one at which the NVT pressure equals the applied pressure.**

**3. Expand $f$ about the peak.** The first derivative is zero there, so

$$f(V) \approx f(V^*) + \tfrac12 f''(V^*)\,(V - V^*)^2$$

with $f''(V^*) < 0$. Write $f''(V^*) = -1/\sigma^2$.

**4. Do the Gaussian integral:** $\int_{-\infty}^{\infty}\exp\!\left[-\frac{(V-V^*)^2}{2\sigma^2}\right]dV = \sqrt{2\pi}\,\sigma$. So

$$\Delta \approx \frac{1}{V_0}\,Q(N,V^*,T)\,e^{-\beta PV^*}\,\sqrt{2\pi}\,\sigma$$

**5. Take the log and multiply by $-kT$:**

$$\ln\Delta \approx \ln Q(N,V^*,T) - \beta PV^* + \ln\frac{\sqrt{2\pi}\,\sigma}{V_0}$$

$$G = -kT\ln\Delta \approx \underbrace{-kT\ln Q(N,V^*,T)}_{A(N,V^*,T)} + PV^* - kT\ln\frac{\sqrt{2\pi}\,\sigma}{V_0}$$

$$\boxed{\;G \approx A(N,V^*,T) + PV^*\;}$$

which is the thermodynamic definition $G = A + PV$. The leftover log term grows only like $\ln N$, while $A$ and $PV$ grow like $N$, so for large $N$ the two ensembles give the same thermodynamics. They differ only in what fluctuates.

**6. What σ is.** Since $\partial\ln Q/\partial V = \beta P_\text{NVT}(V)$ (the NVT pressure as a function of $V$), $f''(V) = \beta\,\partial P_\text{NVT}/\partial V$. So

$$-\frac{1}{\sigma^2} = \beta\frac{\partial P}{\partial V} \qquad\Longrightarrow\qquad \sigma^2 = -kT\frac{\partial V}{\partial P} = kT\,V\kappa_T$$

the same as $\sigma_V^2$ in §18.1 ✓.

**7. Ideal-gas check: it is Stirling's formula.** With $\beta P = 1$ and $\Lambda = V_0 = 1$, the integral is exactly $\int_0^\infty V^N e^{-V}dV = N!$ (§13.3). The peak method gives $V^* = N$, $\sigma^2 = N$, and $N^N e^{-N}\sqrt{2\pi N}$, which is Stirling's formula:

| $N$ | exact $\ln N!$ | $N\ln N - N + \frac12\ln(2\pi N)$ |
|---|---|---|
| 10 | 15.1044 | 15.0961 |
| 100 | 363.7394 | 363.7385 |
| 1000 | 5912.1282 | 5912.1281 |

---

<a name="21"></a>

# 21. NPT in simulations: barostats and Monte Carlo volume moves

## 21.1 MD with a barostat

In an NPT MD run (for example LAMMPS `fix npt`, which uses Nosé–Hoover-type thermostat and barostat equations of the Martyna–Tobias–Klein family) the box size is itself a dynamical variable. The equations are built so that a long trajectory samples $p \propto e^{-\beta(E + PV)}$, the distribution of this file. Three practical consequences:

1. **The target pressure is the reservoir's $P$.** It appears in $\Delta$ as a fixed number. The **instantaneous** pressure computed from the virial fluctuates strongly in a small box; only its time average equals $P$.
2. **The box volume fluctuates** with $\sigma_V^2 = kT\langle V\rangle\kappa_T$ (§18.1). You can get $\kappa_T$ from these fluctuations, but only with a barostat that samples the true NPT distribution. A weak-coupling (Berendsen-type) barostat gives the right average volume but suppresses the fluctuations, so its $\kappa_T$ is wrong.
3. **Density comes for free:** $\langle\rho\rangle = Nm/\langle V\rangle$.

## 21.2 Monte Carlo volume moves

**The move.** Pick a new volume $V'$ at random near $V$ (for example $V' = V + $ a random number between $-\delta$ and $+\delta$) and scale every position with the box, keeping the scaled coordinates $\mathbf s^N$ fixed (§14.5). The proposal is symmetric, so the Metropolis rule is

$$\text{acc}(V \to V') = \min\left(1,\ \frac{\pi(V', \mathbf s^N)}{\pi(V, \mathbf s^N)}\right)$$

**The ratio,** from $\pi \propto V^N e^{-\beta PV}e^{-\beta U}$ (§14.5), with $U$ the energy before and $U'$ after:

$$\frac{\pi'}{\pi} = \left(\frac{V'}{V}\right)^N e^{-\beta P(V' - V)}\,e^{-\beta(U' - U)}$$

Write $(V'/V)^N = e^{N\ln(V'/V)}$ and combine the exponents:

$$\boxed{\;\text{acc}(V\to V') = \min\Big\{1,\ \exp\big[-\beta(U' - U) - \beta P(V' - V) + N\ln(V'/V)\big]\Big\}\;}$$

**Numbers** (ideal gas, so $U' = U = 0$; $N = 100$, $\beta P = 0.1$ per volume unit, starting at $V = 1000$, which is the peak $N/\beta P$):

| $V'$ | $-\beta P(V' - V)$ | $N\ln(V'/V)$ | exponent | acceptance |
|---|---|---|---|---|
| 1010 | $-1.000$ | $+0.995$ | $-0.005$ | 0.995 |
| 990 | $+1.000$ | $-1.005$ | $-0.005$ | 0.995 |
| 1100 | $-10.0$ | $+9.531$ | $-0.469$ | 0.626 |

Moves away from the peak in either direction are slightly penalised, so the simulation wanders around $V = N/\beta P$. This is the peak of the figure in §13.1.

> **Two notes.**
> (1) If you step in $\ln V$ instead of $V$, the change of variable $dV = V\,d(\ln V)$ adds one more power of $V$, and $N$ becomes $N + 1$ in the log term.
> (2) If the $N\ln(V'/V)$ term is forgotten, only $e^{-\beta PV}$ is left, which always favours smaller boxes: the 1100 move would be accepted with $e^{-10} = 4.5\times10^{-5}$ and every shrinking move with probability 1, so the box collapses.

---

<a name="22"></a>

# 22. Summary, common slips, practice problems

## 22.1 The chain of results

```
members trade heat AND volume (sliding walls); supersystem isolated
        │  label each member by (V, i); count members in a table n_Vi
        ▼
three constraints              Σ n = η,  Σ n E_i(N,V) = E_T,  Σ n V = 𝒱                  (§7)
        │  Ω = η!/Π_V Π_i n_Vi!,  n* dominates, Stirling
        ▼
Lagrange (α, β, γ)             n*_Vj = e^{-α'} e^{-βE_j(N,V)} e^{-γV}                      (§10)
        │  normalise (Σ n* = η)
        ▼
p_Vj = e^{-βE_j} e^{-γV} / D   D = Σ_V e^{-γV} Q(N,V,T)                                  (§11)
        │  slice at one V → canonical → β = 1/kT
        │  ideal gas: ⟨V⟩ = (N+1)/γ ; compare PV = NkT
        ▼
γ = βP                         p_Vj = e^{-βE_j(N,V)} e^{-βPV} / Δ                         (§12–§13)
        │
        ▼
NPT partition function         Δ = Σ_V Q(N,V,T) e^{-βPV} = (1/V₀)∫ dV Q e^{-βPV}           (§14)
        │  entropy S = −k ΣΣ p ln p ; G = E − TS + PV
        ▼
bridge                         G = −kT ln Δ                                                (§16)
        │  dG = −S dT + V dP + μ dN
        ▼
⟨V⟩ = −kT ∂lnΔ/∂P,  S = k ln Δ + kT ∂lnΔ/∂T,  μ = −kT ∂lnΔ/∂N,  ⟨H⟩ = kT² ∂lnΔ/∂T      (§17)
        │
        ▼
σ_V² = kT⟨V⟩κ_T,  σ_H² = kT²C_P ;  large N:  G ≈ A(V*) + PV*                            (§18, §20)
```

## 22.2 Master formula table

| Quantity | Formula | § |
|---|---|---|
| constraints | $\sum\sum n_{Vi} = \eta$, $\sum\sum n_{Vi}E_i(N,V) = E_T$, $\sum\sum n_{Vi}V = \mathcal V$ | 7 |
| arrangements | $\Omega = \eta!/\prod_V\prod_i n_{Vi}!$ | 8 |
| most probable table | $n^*_{Vj} = e^{-\alpha'}e^{-\beta E_j(N,V)}e^{-\gamma V}$ | 10 |
| multipliers | $\beta = 1/kT$, $\gamma = \beta P$ | 12, 13, 16 |
| probability of a cell | $p_{Vj} = e^{-\beta E_j(N,V)}e^{-\beta PV}/\Delta$ | 13–14 |
| state at a given volume | $p(j\mid V) = e^{-\beta E_j(N,V)}/Q(N,V,T)$ | 12 |
| probability of a volume | $\mathcal P(V) = Q(N,V,T)e^{-\beta PV}/\Delta$; density $p(V) = Q e^{-\beta PV}/(V_0\Delta)$ | 11, 14 |
| partition function | $\Delta = \sum_V Q(N,V,T)\,e^{-\beta PV} = \frac{1}{V_0}\int_0^\infty dV\,Q\,e^{-\beta PV}$ | 14 |
| classical form | $\Delta = \frac{1}{V_0N!\Lambda^{3N}}\int dV\,V^N e^{-\beta PV}\int d\mathbf s^N e^{-\beta U}$ | 14 |
| natural differential | $dG = -S\,dT + V\,dP + \mu\,dN$ | 15 |
| bridge | $G = -kT\ln\Delta$ | 16 |
| volume | $\langle V\rangle = -kT\,(\partial\ln\Delta/\partial P)_{T,N}$ | 17 |
| entropy | $S = k\ln\Delta + kT\,(\partial\ln\Delta/\partial T)_{P,N}$ | 17 |
| chemical potential | $\mu = -kT\,(\partial\ln\Delta/\partial N)_{T,P}$ | 17 |
| enthalpy | $\langle H\rangle = kT^2\,(\partial\ln\Delta/\partial T)_{P,N}$ | 17 |
| volume fluctuation | $\sigma_V^2 = kT\langle V\rangle\kappa_T$ | 18 |
| enthalpy fluctuation | $\sigma_H^2 = kT^2 C_P$ | 18 |
| ideal gas | $\Delta = \frac{kT}{PV_0}\left(\frac{kT}{P\Lambda^3}\right)^N$, $\mu = kT\ln\frac{P\Lambda^3}{kT}$, $P\langle V\rangle = (N+1)kT$ | 19 |
| large $N$ | $G \approx A(N,V^*,T) + PV^*$ with $P = kT\,\partial\ln Q/\partial V$ at $V^*$ | 20 |
| MC volume move | $\min\{1, \exp[-\beta(U'-U) - \beta P(V'-V) + N\ln(V'/V)]\}$ | 21 |

## 22.3 NVT vs μVT vs NPT side by side

| | NVT | μVT | NPT |
|---|---|---|---|
| walls | diathermal, impermeable, rigid | diathermal, permeable, rigid | diathermal, impermeable, **movable** |
| fixed | $N, V, T$ | $\mu, V, T$ | $N, P, T$ |
| fluctuates | $E$ | $E$, $N$ | $E$, $V$ |
| distribution | list $\{n_i\}$ | table $\{n_{Ni}\}$ | table $\{n_{Vi}\}$ |
| constraints | $\eta$, $E_T$ | $\eta$, $E_T$, $\mathcal N$ | $\eta$, $E_T$, $\mathcal V$ |
| new multiplier | — | $\gamma = -\beta\mu$ | $\gamma = +\beta P$ |
| probability | $e^{-\beta E_j}/Q$ | $e^{-\beta E_j(N,V)}e^{\beta\mu N}/\Xi$ | $e^{-\beta E_j(N,V)}e^{-\beta PV}/\Delta$ |
| partition function | $Q = \sum_j e^{-\beta E_j}$ | $\Xi = \sum_N Q\,e^{\beta\mu N}$ | $\Delta = \sum_V Q\,e^{-\beta PV}$ |
| bridge | $A = -kT\ln Q$ | $PV = kT\ln\Xi$ | $G = -kT\ln\Delta$ |
| natural differential | $dA = -S\,dT - P\,dV + \mu\,dN$ | $d(PV) = S\,dT + P\,dV + N\,d\mu$ | $dG = -S\,dT + V\,dP + \mu\,dN$ |
| fluctuation formula | $\sigma_E^2 = kT^2C_V$ | $\sigma_N^2 = kT\,\partial\langle N\rangle/\partial\mu$ | $\sigma_V^2 = kT\langle V\rangle\kappa_T$, $\sigma_H^2 = kT^2C_P$ |
| in simulation | `fix nvt` | grand canonical MC | `fix npt`, NPT MC |

## 22.4 The map of ensembles

![How the ensembles are connected](figures/fig48_ensemble_map.png)

## 22.5 Common slips

1. **$n_{Vi}$ counts members (boxes),** not molecules and not volumes.
2. **First subscript = row = volume $V$; second = column = state $i$.** $n_{12}$ and $n_{21}$ are different cells.
3. **$E_i$ depends on $V$.** The same $i$ at a different $V$ has a different energy, so column sums mean nothing (§6).
4. **The volume constraint is $\sum\sum n_{Vi}\,V$** (each cell's member count times its volume), not $\sum V$.
5. **The $\gamma$-derivative gives $-\gamma V$,** the chosen cell's volume, not $-\gamma$.
6. **Sign:** NPT's factor is $e^{-\beta PV}$ (a penalty on large volume), while μVT's is $e^{+\beta\mu N}$.
7. **$\mathcal P(V)$ is a probability, $P$ is the pressure;** $\Delta$ on its own is the partition function, not a change.
8. **The continuous $\Delta$ needs $1/V_0$.** It only shifts $G$ by a term that does not grow with $N$.
9. **$\langle V\rangle = -kT\,\partial\ln\Delta/\partial P$:** do not drop the minus sign.
10. **$kT^2\,\partial\ln\Delta/\partial T$ at fixed $P$ gives $\langle H\rangle$, not $\langle E\rangle$.**
11. **The $P$ in $\Delta$ is the reservoir's fixed pressure.** The instantaneous pressure in a simulation fluctuates; only its average is $P$.
12. **μPT is not an ensemble for a large system.** At least one amount must be fixed (§3).
13. **The $V^N$ factor** comes from the room the molecules have (§14.5). Forgetting $N\ln(V'/V)$ in MC volume moves makes the box collapse.
14. **$\kappa_T$ from volume fluctuations** needs a barostat that samples the true NPT distribution.

## 22.6 Practice problems

**P1.** A table in the toy ensemble has $n_{11} = 1$, $n_{12} = 1$, $n_{21} = 4$, $n_{22} = 0$, $n_{31} = 3$, $n_{32} = 1$. Find $\eta$, $E_T$, $\mathcal V$ and $\Omega$. Could this table occur in the same supersystem as the table of §6?
<details><summary>Answer</summary>

$\eta = 1 + 1 + 4 + 0 + 3 + 1 = 10$.
$E_T = 1(4) + 1(8) + 4(2.5) + 0(5) + 3(2) + 1(4) = 4 + 8 + 10 + 0 + 6 + 4 = 32\varepsilon$.
$\mathcal V = 2(1) + 4(2) + 4(3) = 2 + 8 + 12 = 22$.
$\Omega = 10!/(1!\,1!\,4!\,0!\,3!\,1!) = 3\,628\,800/(24 \times 6) = 25\,200$.
No: $E_T$ and $\mathcal V$ differ from $36.5\varepsilon$ and 20, and both are fixed in an isolated supersystem.
</details>

**P2.** Differentiate $\sum_{V'}\sum_i n_{V'i}\,V'$ with respect to $n_{21}$.
<details><summary>Answer</summary>

Only the $n_{21}\cdot 2$ term contains $n_{21}$, so the derivative is $2$, the volume of that cell.
</details>

**P3.** Repeat the toy calculation of §11 with $\beta\varepsilon = 0.5$ but $\gamma = 1.0$. Find $\mathcal P(1)$, $\mathcal P(2)$, $\mathcal P(3)$. Which way did the distribution move, and why?
<details><summary>Answer</summary>

Weights: $(1,1)$: $e^{-3} = 0.0498$; $(1,2)$: $e^{-5} = 0.0067$; $(2,1)$: $e^{-3.25} = 0.0388$; $(2,2)$: $e^{-4.5} = 0.0111$; $(3,1)$: $e^{-4} = 0.0183$; $(3,2)$: $e^{-5} = 0.0067$. Total $D = 0.1315$.
$\mathcal P(1) = (0.0498 + 0.0067)/0.1315 = 0.43$, $\mathcal P(2) = 0.38$, $\mathcal P(3) = 0.19$.
Toward small $V$: a larger $\gamma = P/kT$ is a higher pressure, which makes the $e^{-\gamma V}$ penalty heavier.
</details>

**P4.** Argon at 300 K and 2 bar, $N = 2.4\times10^7$. Find $\gamma$ and $\langle V\rangle$.
<details><summary>Answer</summary>

$\gamma = P/kT = 2\times10^5/4.142\times10^{-21} = 4.83\times10^{25}\ \text{m}^{-3} = 4.83\times10^{7}$ per μm³.
$\langle V\rangle = N/\gamma = 0.497\ \mu\text{m}^3$, half of the 1-bar value.
</details>

**P5.** Starting from $\Delta = \sum_V\sum_j e^{-\beta E_j(N,V)}e^{-\beta PV}$, show directly that $\langle V\rangle = -kT\,\partial\ln\Delta/\partial P$.
<details><summary>Answer</summary>

Only $e^{-\beta PV}$ depends on $P$: $\partial\Delta/\partial P = \sum\sum(-\beta V)e^{-\beta E_j}e^{-\beta PV} = -\beta\Delta\langle V\rangle$. Divide by $\Delta$: $\partial\ln\Delta/\partial P = -\beta\langle V\rangle$, so $\langle V\rangle = -kT\,\partial\ln\Delta/\partial P$.
</details>

**P6.** Find $\beta\mu$ for argon at 300 K and 10 bar from $\mu = kT\ln(P\Lambda^3/kT)$.
<details><summary>Answer</summary>

At 1 bar $\beta\mu = -16.14$. Multiplying $P$ by 10 adds $\ln 10 = 2.30$: $\beta\mu = -13.84$.
</details>

**P7.** A 5 nm cube of liquid water at 298 K ($\kappa_T = 4.52\times10^{-10}\ \text{Pa}^{-1}$). Find $\sigma_V/\langle V\rangle$.
<details><summary>Answer</summary>

$V = 1.25\times10^{-25}\ \text{m}^3$, $kT\kappa_T = 1.86\times10^{-30}\ \text{m}^3$. $\sqrt{1.86\times10^{-30}/1.25\times10^{-25}} = \sqrt{1.49\times10^{-5}} = 3.9\times10^{-3}$, i.e. 0.39 %.
</details>

**P8 (a pressure-driven switch).** A molecule (fixed $N$) has two states only: **compact**, volume $a$, energy 0; and **expanded**, volume $b > a$, energy $-\varepsilon$. Find $\Delta$, the probability of each state, $\langle V\rangle$, and the pressure $P^*$ at which both are equally likely. Evaluate for $a = 1$, $b = 2$, $\beta\varepsilon = 1$ at $\beta P = 0.5$ and $1.5$.
<details><summary>Answer</summary>

$\Delta = e^{-\beta Pa} + e^{\beta\varepsilon - \beta Pb}$.
$p_\text{compact} = e^{-\beta Pa}/\Delta$, $p_\text{expanded} = e^{\beta\varepsilon - \beta Pb}/\Delta$.
Ratio $p_\text{expanded}/p_\text{compact} = e^{\beta[\varepsilon - P(b - a)]}$, which equals 1 at $P^* = \varepsilon/(b - a)$.
$\langle V\rangle = a\,p_\text{compact} + b\,p_\text{expanded}$.
Numbers ($\beta P^* = 1$): at $\beta P = 0.5$, $p_\text{expanded} = 0.62$, $\langle V\rangle = 1.62$; at $\beta P = 1.5$, $p_\text{expanded} = 0.38$, $\langle V\rangle = 1.38$. Pressure pushes the molecule into the compact state.
</details>

**P9.** NPT Monte Carlo for an ideal gas, $N = 100$, $\beta P = 0.1$, $V = 1000$. What is the acceptance probability of the move to $V' = 1100$? What would it be if you forgot the $N\ln(V'/V)$ term, and what would the box do?
<details><summary>Answer</summary>

Exponent $= -0.1(100) + 100\ln 1.1 = -10 + 9.531 = -0.469$, acceptance $e^{-0.469} = 0.626$.
Without the log term: $e^{-10} = 4.5\times10^{-5}$, and every shrinking move would have a positive exponent and be accepted. The box would collapse.
</details>

**P10.** Using §19 and the NVT ideal gas ($\langle E\rangle = \frac32 NkT$), show that $C_P - C_V = Nk$.
<details><summary>Answer</summary>

$C_P = \partial\langle H\rangle/\partial T = \frac52 Nk$ (dropping the $+1$), $C_V = \partial\langle E\rangle/\partial T = \frac32 Nk$, difference $Nk$ (per mole, $R$).
</details>

**P11.** Show that $\sigma_V^2 \ge 0$ forces $\kappa_T \ge 0$. What would a negative $\kappa_T$ mean physically?
<details><summary>Answer</summary>

$\sigma_V^2 = kT\langle V\rangle\kappa_T$ with $kT > 0$, $\langle V\rangle > 0$, and a variance is never negative, so $\kappa_T \ge 0$. A negative $\kappa_T$ would mean that raising the pressure makes the system **expand**, which is unstable: any small push would run away.
</details>

**P12.** In §19.7, take $y = 0.9$. What is $\langle N\rangle$? Why can no choice of $\mu$ give a stable system with $N \approx 10^{23}$?
<details><summary>Answer</summary>

$\langle N\rangle = 0.9/0.1 = 9$. To get $10^{23}$ you need $y = 1 - 10^{-23}$ exactly; the slightest change in $\mu$ either empties the system ($\langle N\rangle$ small) or sends it past $y = 1$, where the sum blows up. Nothing in μPT holds the size in place (§3).
</details>

**P13 (stretch).** Use the peak method of §20 on $\int_0^\infty V^N e^{-V}dV$ to derive Stirling's formula, and check it at $N = 10$.
<details><summary>Answer</summary>

$f(V) = N\ln V - V$; $f'(V) = N/V - 1 = 0$ gives $V^* = N$; $f''(V^*) = -N/V^{*2} = -1/N$, so $\sigma^2 = N$. Then $\int \approx e^{f(V^*)}\sqrt{2\pi}\sigma = N^N e^{-N}\sqrt{2\pi N}$, so $\ln N! \approx N\ln N - N + \frac12\ln(2\pi N)$. At $N = 10$: $15.0961$ vs exact $15.1044$.
</details>
