# Referee report: friction bounds in Langevin dynamics (own derivations and code; no other file in the parent folder was opened)

By a session of Claude Opus 5.6 (Anthropic), 2026-12-24. "The brief" is `CLAIMS.txt`. The outputs `out_*.txt` in this folder were made later by running the same programs again.

## Structure used
Generator L = A + g S on L2(equilibrium), A skew (Hamiltonian flow), Sigma = -S self-adjoint >= 0. Let psi solve (g Sigma - A) psi = f. Skewness gives
Q = <f,psi> = g <psi,Sigma psi>. Parity p -> -p is NOT needed anywhere below.

**Spectral form (stronger than C1 and C2).** If Sigma is invertible, T = Sigma^-1/2 A Sigma^-1/2 is skew and
Q(g) = int g/(g^2+w^2) dmu(w), mu >= 0 independent of g. If Sigma has a kernel (functions of x), use Sigma+eps and let eps -> 0: weight may
escape to w = infinity and becomes the term g*Qh. So Q(g) = g Qh + Ql/g + int_(0,inf) g/(g^2+w^2) dmu. In ln g each piece is a sech.

## C1 TRUE. Proof (Bessel)
Let -L_h u_h = f be the Smoluchowski equation at unit friction, so Qh = <f,u_h> = <|grad u_h|^2>. Let u_l be the maximiser of 2<f,u>-<u,Sigma u> on ker A, so
Ql = <f,u_l> = <u_l,Sigma u_l>. Put w = p.grad u_h (general Gamma: Gamma^-1 p.grad u_h). Then A u_h = Sigma w. In the semi-inner product [a,b] = <a,Sigma b>:
[psi,psi] = Q/g; [psi,w] = <psi,A u_h> = <(g Sigma - A)psi,u_h> = Qh; [psi,u_l] = Ql/g; [w,w] = Qh; [u_l,u_l] = Ql; [w,u_l] = <A u_h,u_l> = -<u_h,A u_l> = 0.
Bessel: Q/g >= Qh + Ql/g^2. QED.
Points checked:
- Ql exists always: g Q(g) is nondecreasing in g, so its limit at g -> 0 exists, and Q finite at one g means finite at all g. The limit equals the ker A
  variational value by monotone convergence of closed forms. If u_l or u_h does not exist (rough f), use trial functions and take the supremum.
- "Energy diffusion" is the right name for Ql only if energy is the only invariant. In general ker A holds all invariants: which well (diffusion on the
  Reeb graph), angular momentum, separable energies, KAM tori. Example: 2D isotropic harmonic, f = x1^2-x2^2: energy-only Ql is 0, the true one is 2.
  C1 is true with the full Ql, and weaker but true with energy only.
- Separatrix: functions in the form domain are H1 in p, so they are continuous across it. Convergence g Q -> Ql is slow there (~ sqrt g).
- Flat potential: Ql = 0 for f = cos x, bound holds. f must have mean zero. Equilibrium must be normalisable.
- Domain step: <A psi,u_l> = -<psi,A u_l> for H1_p functions with A psi in H^-1_p is the standard kinetic-space skewness (by mollification). I cite it, I did not prove it.
- Equality x^2/2, f = x^2: Q = 2(g+1/g), Qh = Ql = 2. Confirmed. (See the correction at the end.)
Numerics: Hermite-Fourier continued fraction and a separate Reeb-graph quadrature for Ql (agree with g->0). Differential evolution over 14 parameters
(V, f, g; 8 runs, ~2300 evaluations each): smallest slack +3.2e-4, never negative. 2D nonseparable torus consistent. (Added by the author of the page on 27 December 2026: for the sum bound C1 this last sentence has no support from `t2d.py`, which left out the term Ql/g; see the corrections at the end. The sum in two dimensions is tested in `../torus2d.py`, with a larger value in place of Ql.)

## C2 TRUE (Q and D)
s is the mu-average of s_w = (w^2-g^2)/(w^2+g^2), and each sech obeys q_w(g e^c)/q_w(g) = 1/(cosh c - s_w sinh c). That is convex in s_w:
Jensen gives the lower bound, the chord between s_w = -1 and +1 gives the upper bound, and |s| <= 1. D uses f = p; same proof (periodic, no tilt).
Upper bound attained iff mu sits on {0, infinity} (= equality in C1); lower iff mu is one point. Adversarial search: no violation (min slack 1e-6 for Q, 1e-11 for D, the latter at V = 0).

## C3 TRUE as a high-barrier statement
Apply C1 to f = indicator of the well minus its mean: Q = pA pB/(kAB+kBA) with relative corrections O(1/exp(barrier)). Same rate definition is needed in all three terms:
in a double well k_ED contains the chance of falling back (1/2 for symmetric wells). For one-way escape take the outer well with much larger action.
It is not an exact finite-barrier statement about eigenvalues: with no barrier (harmonic well) the slowest rate gives 1/lambda = (g+sqrt(g^2-4))/2 < g = 1/lambda_Smol for g > 2.
Two-well circle, barrier 1..12, g 0.01..20: 1/lambda over the bound is 1.001 to 2.64. With Kramers' formula instead of Smoluchowski the ratio falls to 0.83-0.86: violated, so the warning is right.

## C4 TRUE
AM-GM on C1. Equality needs equality in C1.

## C5 FALSE for small A
As A -> 0, Q_min -> sqrt(pi/2)/2 = 0.627 (ballistic) and Qh -> 1/2, but Ql ~ 0.46-0.48 A^1.5 (0.456 at A = 0.03, still rising) -> 0 (only the trapped sliver |p| < ~sqrt A has a nonzero orbit average).
The ratio grows like A^(-3/4) without limit.
A: 0.03 -> 9.37; 0.05 -> 6.57; 0.1 -> 4.14; 0.15 -> 3.20; 0.2 -> 2.70; 0.5 -> 1.66; 1 -> 1.27; 5 -> 1.007. Factor 3 is crossed at A = 0.167.
Repair: "for every A >= 0.17" (numerical, on the values tested).

## C6 TRUE, one wording trap
Own solver (Hermite in p and z, Fourier in x), converged in basis: 8.851, 17.974, 39.129, 83.057 at c = 1; local s = 1.116 at g = 10; secant 10->20 is 1.122.
c = 0.3, g = 10: 13.76. Monte Carlo (dt = 0.05, T = 150): 13.70 +- 0.07.
26.8 is right only if Ql is that of the MEMORY dynamics (Ql = 46.4 at c = 0.3, 5.83 at c = 1). With the memoryless Ql = 1.786 the bound is 22.4. Both are violated; say which one is meant.
"Special to memoryless friction" is right as "can fail with memory". In c at fixed product g c the memory model has the form A + c S, so there the bounds hold again.

## C7 TRUE, but the hypothesis is misnamed
Needed: S self-adjoint in L2(equilibrium), independent of g. Parity is superfluous. Also g*Qh must use the thermostat's own mobility <p Sigma^-1 p>
(1 for Andersen/BGK full resampling; partial resampling p' = r p + ... gives 1/(1-r)).
If "reversible" only means generalised detailed balance (S* = R S R, S not symmetric) it is false: S = [[-1,-2,0],[2,-1,0],[0,0,-1]], A acting on components 2,3 only, f = e1:
g Q falls from 1 to 0.2, so s < -1 and C1 fails.
Andersen, 60 random potentials: no violation of |s| <= 1 or of C1 with Ql replaced by the larger implied estimate g0 Q(g0) - g0^2 Qh (t7.py).

## C8 TRUE as defined in the brief (I tried to break it and could not)
The field adds B(p1 d2 - p2 d1) (or B(x)) to A; it is skew, so every proof above goes through, and A u(x) = p.grad u is unchanged, so Qh is the ordinary field-free Smoluchowski value.
Parity is lost, but parity was never needed. 2D nonseparable torus with B = 3, isotropic and anisotropic Gamma: |s| < 1, C1 fine. (Added by the author of the page on 27 December 2026: "C1 fine" has no support from `t2d.py`, for the same reason; the slopes it printed are not affected. See the corrections at the end.) Random skew A without parity: |s| <= 1.
Two readings ARE false, and the smallest counterexample is explicit: V = |x|^2/2 in 2D, f = |x|^2 - 2, Q(g) = 2g + 2(1+B^2)/g exactly.
(i) If "overdamped" keeps the field, dx = -(g-BJ)^-1 grad V dt + noise, then Q_over = 2g + 2B^2/g, and Q_over + Ql/g = 2g + 2(1+2B^2)/g > Q. At B = g = 1: 8 against Q = 6.
(ii) If Ql is taken without the field: f = x1^2-x2^2, B = 0.5: Ql(0) = 2 but g Q -> 0. At g = 0.1: bound 20.2, Q = 0.97.
So Ql must be recomputed with the field, and Qh must be the field-free one. What would break |s| <= 1 is a skew term that scales with g (field proportional to friction).

## (a) Can the lower bound in C2 be attained?
- Position observable f(x), |s| < 1, c != 0: NO. It needs mu at one finite w, but every nonzero f(x) has Qh > 0 (Qh >= <f^2>^2/<|grad f|^2>).
  At |s| = 1 both bounds coincide, e.g. f = V'(x) on the line: Q = g exactly. Best local concavity -(lnQ)''/(1-s^2) found with |s| < 0.5 was 0.29 (1 = attained); search, not a proof.
- General observables: YES. V = x^2/2, f = h4(p) - sqrt(3/2) h2(x) h2(p) (normalised Hermite, even in p), w^2 = 4/3: equality for every c to 1e-8.
- D(g): in a magnetic field with V = 0, D = g/(g^2+B^2): equality for every c. Without field, only the trivial V = 0, D = 1/g was found.

## (b) Cleanest proof of C1: the Bessel paragraph above.

## (c) Exact class
L = A + g S with A skew, S self-adjoint <= 0, both independent of g. Parity, dimension, ergodicity mechanism and the form of the thermostat do not matter.
Sharp in S (finite-dimensional proof): if S is not self-adjoint and S_sym is negative definite, pick an eigenvector f of S_sym with S_skew f != 0 and a skew A whose kernel contains f and is otherwise as small as
possible. Then Ql >= <f^2>/sigma but g Q(g) -> <f,(-S)^-1 f>, strictly below <f^2>/sigma, as g -> infinity. So C1 for all A and f holds iff S is self-adjoint. For one fixed A it is only sufficient.

## Files
core.py solver; t1 validation; t2 adversarial C1/C2; t2d 2D with field; t3, t3b rates (the energy-diffusion eigenvalues in t3.py lose precision at barrier >= 5; use t3b.py);
t5 C5; t6, t6b, t6mc memory; t7 Andersen; t8 field and non-self-adjoint S; ta, ta2 question (a).

## Corrections, 2026-12-24 (added by the author of the page after later reviews)
In C1, for one dimension, V = x^2/2 and f = x^2 - 1 the value is Q = g + 1/g (Qh = Ql = 1), not 2(g + 1/g). The equality is not affected.
`t2d.py` prints Q/(g Qh) under the name of the sum, because its second term is multiplied by zero. The sum is tested in `../torus2d.py`. In the search of `t2.py` for C1 only 13 of the 14 parameters matter, and the
number of evaluations depends on the speed of the machine.
