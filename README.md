# An upper limit on hopping rates over high barriers for friction without memory, and a one-way slope test for memory

**AI-generated (model: Claude Opus 5.6, by Anthropic) and not peer reviewed.** Written and checked by sessions of this model on 24 December 2026. No person has checked the physics. Please read it as a claim to be tested,
and report mistakes in the issue tracker of this repository.

## 1. In plain words
A particle that must hop over a barrier while it is jostled by its surroundings hops slowly when the friction is very weak (it rarely gains enough
energy) and slowly when the friction is very strong (it crawls). For the region in between, a common shortcut adds the two waiting times, the one for weak and the one for strong friction. It was
introduced as a convenient approximation.

For ordinary friction (friction without memory) we show:

- **Proved, for integrated correlation times** (the area under the normalised correlation function): the sum is never larger than the true value, for any number of particles and any strength of the friction, if the
  strong-friction part is taken from the Smoluchowski equation, which describes motion so strongly damped that inertia no longer matters.
- **For the rate over a high barrier** the same follows in the limit of high barriers: the mean waiting time is not shorter than the sum, so this form of the shortcut gives a rate that is too high, or exact.
  This last step is argued, not proved in detail.
- The more common form of the shortcut uses Kramers' formula for moderate to strong friction, which keeps the inertia at the barrier top. **That form is not a limit**: in a double well the true rate is up to about 20% higher (barrier 3 kT).

**How useful is the limit?** It is sharp only at weak and at strong friction. In between there is an older and better one, transition-state theory: count every crossing of the barrier top as a hop, and the
rate you get is never too low, whatever the friction. Near the best friction the new limit lies above that old one by a factor that grows with the barrier (1.2 at 2 kT, 3.0 at 20 kT, table in section 4). What the sum adds is the
right slope on both sides, from two quantities that are easy to compute.

The same argument limits how steeply such quantities can depend on friction: doubling the friction changes an integrated correlation time, a self-diffusion coefficient, or the rate over a high barrier by at most
a factor of 2, up or down. A decay time fitted to the tail of a correlation function is not covered.
If a measurement or a simulation shows more than that, with everything else held fixed, in equilibrium, then simple friction without memory is ruled out; the natural explanation is
memory (the surroundings respond with a delay). The test works in one direction only: a gentle slope does not show that memory is absent. A published simulation from 1991, in which memory was built in, shows such a steep fall (section 5).

## 2. Statement
Let L = A + g S generate an equilibrium process with stationary measure pi, with A skew and S self-adjoint and <= 0 in L2(pi), both independent of g > 0. Example:
Langevin dynamics dx = p dt, dp = -grad V dt - g Gamma p dt + sqrt(2 g T Gamma) dW (unit masses), Gamma any fixed symmetric positive definite friction matrix, any V with a normalisable
equilibrium. A fixed magnetic field may be added to A; then g Qh is the Smoluchowski value WITHOUT the field, and Ql must be computed WITH it. For a mean-zero observable f let

    Q(g) = int_0^inf <f(0) f(t)> dt = <f, (-L)^-1 f>       (correlation time = Q/<f^2>).

Let g Qh be the strong-friction value (for f(x): the overdamped, Smoluchowski equation) and Ql = lim_{g->0} g Q(g) the weak-friction value (diffusion of the
energy and of any other conserved quantity, including "which well").

**Theorem 1.** Q(g) >= g Qh + Ql/g for every g > 0. Equality for V = x^2/2, f = x^2 - <x^2> (known: Skeel, Hartmann, [arXiv:2106.11597](https://arxiv.org/abs/2106.11597), sec. 5; Ye, Wang, Zhang, [arXiv:2611.40263](https://arxiv.org/abs/2611.40263) (version 2), Lemma 1).

**Theorem 2.** Q(g) = g Qh + Ql/g + int g/(g^2 + w^2) dmu(w), mu >= 0. Hence, with s = d ln Q/d ln g at g: |s| <= 1 and, for every real c,

    1/(cosh c - s sinh c)  <=  Q(g e^c)/Q(g)  <=  cosh c + s sinh c .

The same holds for the self-diffusion coefficient D(g) in a periodic potential (f = velocity).

**Corollary 1 (rates; argued, see section 3).** For escape over a high barrier, 1/k >= 1/k_ED + 1/k_SD, k_ED the energy-diffusion rate and k_SD the Smoluchowski (spatial-diffusion) rate, all three
with the same definition of the rate. It is a statement about the limit of high barriers. Near the best friction transition-state theory gives a lower, that is better, upper limit. It is FALSE if k_SD is replaced by Kramers' moderate-to-strong-friction rate (the ratio of the two sides falls to 0.83, `referee/t3b.py`).

**Corollary 2 (best friction).** min over g of Q >= 2 sqrt(Qh Ql): for a fixed shape Gamma of the friction and fixed masses, no friction strength g makes the integrated correlation time of f shorter than
2 sqrt(Qh Ql)/<f^2>. (Qh and Ql depend on Gamma; the bound is empty if Ql = 0. For the harmonic well it is eq. (5.21) of Ye, Wang, Zhang.)

**Corollary 3 (memory test).** Vary one friction constant at fixed potential, temperature and masses. If a log slope of a correlation time (or of a high-barrier rate, or D)
leaves [-1, 1], or a rate exceeds (1/k_ED + 1/k_SD)^-1, the dynamics is not of the form A + g S with fixed A and S: the friction has memory, or the system is not in equilibrium, or the dissipation is not
self-adjoint (for example a friction matrix with an antisymmetric part), or something else changed with g (only a part or the shape of the friction, the potential, a magnetic term). "Correlation time"
means Q/<f^2>, not a fitted decay time, and "rate" means a high-barrier rate.
The converse is not true: memory often leaves the slope inside [-1, 1].

## 3. Proof
*Theorem 1.* Write B = -S >= 0 and [a,b] = <a, B b>. Let psi solve (g B - A) psi = f; since A is skew, Q = g [psi,psi]. Let u_h be a function of x with A u_h = B w and <f,u_h> = Qh
(Langevin: u_h solves the Smoluchowski equation at unit friction and w = Gamma^-1 p . grad u_h). Let u_l maximise 2<f,u> - [u,u] over ker A, so <f,u_l> = [u_l,u_l] = Ql. (The maximum equals lim g Q(g): with u = v/g, g Q(g) = sup_v 2<f,v> - [v,v] - g^-2 <A v, B^-1 A v>, which falls to the maximum over ker A as g -> 0,
by monotone convergence of closed forms.) Then
[psi,w] = <psi, A u_h> = <(gB - A) psi, u_h> = <f,u_h> = Qh, because B u_h = 0; [psi,u_l] = Ql/g; [w,w] = Qh; [w,u_l] = <A u_h, u_l> = -<u_h, A u_l> = 0. Bessel's inequality for the
orthogonal pair w, u_l gives Q/g >= Qh + Ql/g^2. (If a maximiser does not exist, use trial functions and take the supremum. For Langevin dynamics the step
<A psi,u> = -<psi,A u> is assumed here: it holds if psi can be approximated by smooth functions in the natural norm. For a periodic potential that is Proposition 2.2 of Albritton, Armstrong, Mourrat, Novack, [arXiv:1902.04037](https://arxiv.org/abs/1902.04037).)

*Theorem 2.* If B is invertible, K = B^-1/2 A B^-1/2 is skew and Q(g) = <h,(g-K)^-1 h> with h = B^-1/2 f, which is int g/(g^2+w^2) dmu(w) by the spectral theorem. (For Langevin dynamics K is unbounded. Do this step in finite-dimensional truncations, where it is elementary, and pass to the limit; that the
limit is the right solution uses the same assumption as in Theorem 1.) A kernel of B is handled by B + eps, eps -> 0;
the weight that escapes to w = infinity contributes the term g Qh, the weight at w = 0 the term Ql/g. Each term is, in ln g, a sech with slope s_w in [-1,1], and it changes by the factor 1/(cosh c - s_w sinh c) when g -> g e^c.
This is convex in s_w and s is the average of s_w: Jensen gives the lower bound, the chord from -1 to 1 the upper bound.

*Corollary 1.* Two wells: take f = indicator of well A minus its mean; Q = p_A p_B/(k_AB + k_BA) = p_A p_B^2/k_AB, up to corrections that vanish for high barriers, also in Qh and Ql. All three rates are
then two-well rates, which include the chance of falling back. One-way escape: let the outer well B have a much larger action, so that a particle that has crossed does not come back before it is trapped; k_AB is
then the escape rate, and the potential near A and the barrier is unchanged. This limit is argued, not proved in detail.

## 4. Checks
Units: mass = kT = 1. In the double-well row V = A cos 2x, f = sin x, and "rate" means <f^2>/(2Q).

| Test | Result |
|---|---|
| V = A cos x, f = cos x; A = 0.5, 2, 5; 9 frictions from 0.03 to 30 each, 27 cases (`t1.py`) | Q/(g Qh + Ql/g) between 1.0001 and 1.63, never below 1; tends to 1 at both ends |
| Double well, barriers 2, 5, 8 kT; 39 frictions from 0.02 to 40 each, 117 cases (`t2.py`) | the same ratio is never below 1.0012 and rises to 1.76, 1.86, 2.21: so much the shortcut overestimates the rate. At weak friction it falls to 1 only slowly (still 1.15 to 1.22 at g = 0.02) |
| Theorem 2 for all pairs of these frictions (`t2.py`) | both bounds hold; the closest pair stays 5 parts in ten million below the upper one |
| Two dimensions, a potential that does not separate, with and without a magnetic field, equal and unequal friction (`torus2d.py`) | no violation of the sum bound, also with a larger value in place of Ql; slopes between 0.11 and 0.97 |
| A second session of the same AI model as referee, with its own solver: search for a violation over the potential, f and g, 13 parameters, 8 runs of 70 seconds (`referee/t2.py`); Andersen collisions (`referee/t7.py`) | no violation; smallest slack +3e-4 in the first search, +8e-4 in the stored repetition (`referee/out_t2.txt`) |
| Friction with memory, kernel g c exp(-c t), V = cos 2x, f = sin x (`t4_slope.py`, `sim_mem2.py`, referee) | bounds FAIL as they should: c = 1 gives Q = 8.85, 17.97, 39.13, 83.06 at g = 5, 10, 20, 40, slopes up to 1.12; c = 0.3, g = 10 gives Q = 13.77 against a sum of 26.8 (`t3_memory.py`; 13.76 with the finer solver of the referee, `referee/t6.py`). Two spectral codes agree; two simulations agree within their errors with the five values of Q they were run for, but are too noisy to show a slope above 1 by themselves. (The sum uses the weak-friction limit of the memory dynamics itself, 46.4, `referee/t3b.py`; with the memoryless limit it is 22.4, also violated) |
| Grote-Hynes theory for the same kernel (`gh_slope.py`) | abs(slope) > 1 exactly when 3 l^2 + 2 c l < 1 (l = reactive frequency / barrier frequency, c in the same unit): always reached at strong enough friction |

How good is the limit? Double well as above, rates divided by the rate of transition-state theory (`turnover.py`):

| barrier | largest true rate | largest value of the new limit | largest ratio limit / true rate |
|---|---|---|---|
| 2 kT | 0.77 | 1.23 | 1.76 |
| 5 kT | 0.75 | 1.35 | 1.86 |
| 8 kT | 0.81 | 1.76 | 2.21 |
| 12 kT | 0.86 | 2.25 | 2.64 |
| 16 kT | 0.88 | 2.65 | 3.01 |
| 20 kT | 0.90 | 3.01 | 3.33 |

All programs and checks are by one family of AI models. Their agreement counts for less than that of independent people.

## 5. In published numbers
Tucker, Tuckerman, Berne, Pollak, J. Chem. Phys. 95, 5809 (1991), Table I: simulated escape over a 10 kT barrier, Gaussian memory of fixed width, only the friction constant a varies.
k/k_TST = 0.43, 0.29, 0.17, 0.097 at a = 7, 10, 14, 20 (k_TST is the rate if every crossing of the barrier top counted as a hop). The slopes between neighbours are -1.10, -1.59, -1.57; doubling a from 10 to 20 divides the rate by 3.0
(2.8 to 3.2 if both rates are off by 0.005, the largest scatter that the paper quotes). Without memory it could at most be divided by 2. The memory was put into this simulation by its authors, so the table illustrates the test; it does not reveal anything hidden.
The authors describe this regime as solvent caging (repeated recrossing at the barrier top) and do not discuss a limit on the slope. Lindenberg, Romero, Sancho ([arXiv:cond-mat/9809080](https://arxiv.org/abs/cond-mat/9809080), Fig. 1; values read off the figure): steepest slope -1.40 at memory time 3 (one noisy pair at memory time 2 gives -1.65), -0.84 without memory.
A case the slope test misses: Straub, Borkovec, Berne 1986, Table I (memory time proportional to friction), slopes within -1.01 to 0.64 (in the series where the memory time, in units set by the barrier frequency, is 4/3 of the friction; the -1.01 is -1 within its error bars).
An erratum and addendum to that paper exists (J. Chem. Phys. 86, 1079, 1987). We could not read it, so we do not know whether it changes this table or the formula quoted in section 6.
In experiments the viscosity is varied, not the friction, and additives can move the barrier; a viscosity exponent above 1 is then a hint, not a proof. An exponent between 0 and 1 is allowed without any memory.

## 6. What was known
- Transition-state theory as an upper limit on the rate at every friction is textbook knowledge: Haenggi, Talkner, Borkovec, Rev. Mod. Phys. 62, 251 (1990), p. 262 and eq. (2.24).
- The formula of Corollary 1: Straub, Borkovec, Berne, J. Chem. Phys. 84, 1788 (1986), eq. (15), as an approximation. Haenggi, Talkner, Borkovec, Rev. Mod. Phys. 62, 251 (1990), eqs. (6.1)-(6.2), give the additive form with
  Kramers' rate and call it ad hoc. Heuristic forms with extra positive terms: Kappler, Hinrichsen, Netz ([arXiv:1907.12883](https://arxiv.org/abs/1907.12883)).
- abs(s) <= 1 for position observables: Ye, Wang, Zhang ([arXiv:2611.40263](https://arxiv.org/abs/2611.40263), version 2), Theorem 3 and its proof. Q >= overdamped value: the same paper, eq. (5.14), left half, credited there to Dechant et al. ([arXiv:2303.13038](https://arxiv.org/abs/2303.13038)).
  The right half of eq. (5.14) is an upper bound of the same form, Q <= g Qh + c/g, with c the mean square of the second derivatives of the solution of the overdamped equation. Theorem 1 is its counterpart from below, with the
  weak-friction value Ql in place of c. Of all earlier results we know, this one is the closest.
- For D(g) in one dimension: Hairer, Pavliotis ([arXiv:0707.2352](https://arxiv.org/abs/0707.2352)), eq. (4.4), already prove D(g) >= Ql/g, which is Theorem 1 for this case (Qh = 0).
- The integral formula for A + g S: Pavliotis ([arXiv:1002.4103](https://arxiv.org/abs/1002.4103)), eq. (3.8), for bounded operators, without these consequences.
- Reading memory off rates that are too fast: Dalton, Kiefer, Netz ([arXiv:2309.07521](https://arxiv.org/abs/2309.07521)); Ferrer et al. ([arXiv:2010.12740](https://arxiv.org/abs/2010.12740)). No proof of a limit there.
- The mathematics is close to known results and is presented as a short corollary, not as a new kind of theorem. Pavliotis' formula (above) and Duncan, Lelievre, Pavliotis ([arXiv:1506.04934](https://arxiv.org/abs/1506.04934)),
  eq. (33), already contain the weak-dissipation term. In advection-diffusion, Fannjiang and Papanicolaou (SIAM J. Appl. Math. 54, 333, 1994), eq. (3.24), write the effective diffusivity as an infimum of eps a + b/eps, from which the
  same sum bound follows in one line (we did not find that line in print); [arXiv:2404.18754](https://arxiv.org/abs/2404.18754), sec. 4.2, prints the one-limit bound and the case of equality. Avellaneda and Majda (Commun. Math. Phys. 138, 339, 1991),
  sec. 4, derive two-sided Pade bounds from expansion coefficients, not from the two limits. They also remark (p. 357) that known values at one or more points give bounds elsewhere; Theorem 2 is an explicit case of that idea, with the value and the slope at one point. What Langevin dynamics needs in addition is a dissipation S with a large kernel (all functions of position).
- Not found in three searches (about 130 requests; keyword scans with the key passages read, not every page): that the rate formula of Corollary 1 is an upper limit on the rate; the bounds with the local slope;
  the slope test for memory. "Not found" is not "new".
- UNREAD, main risk: Grote and Hynes 1980; van der Zwan and Hynes 1982-1985; Hynes 1986; Kohen and Tannor 1995 (rates with memory friction; a remark on the steep fall could be there); Visscher 1976;
  Skinner and Wolynes 1978 and 1980; Mel'nikov and Meshkov 1986; Pollak, Grabert, Haenggi 1989; the inequality form of Matthiessen's rule in electron transport, which has the same structure; van Rij and Hirshman 1989 (plasma transport, bounds for the same operator structure).

## 7. Check it yourself
Python 3.10 or newer with numpy 2.0 or newer and scipy. A few seconds to half a minute each; four processes. Every program prints the numbers that are stored next to it (the column `conv` of `t1.py` is rounding noise and changes from run to run).

    python t1.py          # out_t1.txt: 27 cases in a cosine potential
    python t2.py          # out_t2.txt: 117 cases in a double well, and Theorem 2
    python turnover.py    # out_turnover.txt: the limit against transition-state theory
    python torus2d.py     # out_torus2d.txt: two dimensions, magnetic field
    python t3_memory.py   # out_t3_memory.txt: friction with memory, the sum fails
    python t4_slope.py    # out_t4_slope.txt: friction with memory, slopes above 1
    python gh_slope.py    # out_gh_slope.txt: the same in Grote-Hynes theory
    python sim_mem2.py    # out_sim_mem.txt: direct simulation with memory

`referee/REPORT.md` is the report of a second session of the same model (Claude Opus 5.6). It saw only the eight claims in `referee/CLAIMS.txt`, derived them again and used its own code; one of them, C5, was false on purpose and
was caught. The report covers sections 2 to 4, not the published numbers of section 5 and not the literature in section 6. Another session then read this page as a stranger, ran everything again and asked for the changes
that are now in it, among them the comparison with transition-state theory.

## Corrections
Open an issue. A wrong number, a gap in a proof or a missed reference is exactly what this repository asks for. Corrections are recorded with a date next to the claim they change; published text is not rewritten in silence.

## Licence
Text and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Programs: MIT licence. See `LICENSE`.
