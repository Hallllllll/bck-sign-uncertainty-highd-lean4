# Proof of the three squared-radius bounds

## The constant and the witness implication

Let \(r(f)\) denote the infimum of all radii \(r\ge0\) such that \(f(x)\ge0\) whenever \(\|x\|\ge r\). For the Fourier kernel \(e^{-2\pi i x\cdot\xi}\), \(A_+(d)\) is the infimum of \(\sqrt{r(f)r(\widehat f)}\) over nonzero real even admissible Fourier pairs. Both \(f\) and \(\widehat f\) are integrable, nonpositive at zero and eventually nonnegative. The Lean specification uses continuous representatives on Euclidean space, explicitly requires real values and compares their real parts.

For an integrable self-dual radial polynomial Gaussian, strict negativity at the origin gives nontriviality. A nonnegative polynomial tail beginning at \(t_0\) implies \(r(f)\le\sqrt{t_0/(2\pi)}\). Each proof therefore exhibits a witness in the full admissible class and concludes \(A_+(d)^2\le t_0/(2\pi)\). [Specification](lean_proof/HighD/Spec.lean) · [Radial witness implication](lean_proof/HighD/Bound.lean)

## Fourier self-duality

Set \(t=2\pi\|x\|^2\), \(\alpha=d/2-1\). Begin with \(L_0^{(\alpha)}=1\) and the raising identity
\[
(n+1)L_{n+1}^{(\alpha)}=(n+d/2-t)L_n^{(\alpha)}+t(L_n^{(\alpha)})'.
\]
For \(0<a<2\), the Euclidean Fourier transform of the generating Gaussian at \(a\) is the corresponding Gaussian at \(2-a\). Differentiating the identity with respect to \(a\) introduces the sign \((-1)^n\) on the reflected side. The parameter-dependent Gaussian estimates in the proof justify the exchange of differentiation and integration. Evaluating at \(a=1\) yields
\[
\mathcal F\!\left[L_n^{(\alpha)}(2\pi\|x\|^2)e^{-\pi\|x\|^2}\right]
 =(-1)^nL_n^{(\alpha)}(2\pi\|\xi\|^2)e^{-\pi\|\xi\|^2}.
\]
Linearity now applies to every finite rational sum of even modes. In the checked implementation the integral basis is \(2^n n!L_n^{(\alpha)}\). A positive common multiplier clears all coefficient denominators. The theorem `coordinates` in each winner module equates the integral-basis expansion to its stored monomial list. [Parameter estimates](lean_proof/HighD/FourierFamily.lean) · [Fourier eigenfunction bridge](lean_proof/HighD/Fourier.lean) · [Integral coordinates](lean_proof/HighD/RouteCertificate.lean)

## Search, root isolation and the exact cutoff

In dimension two the exchange solver optimized an even Laguerre expansion, then re-solved active contact equations at higher precision. The release construction rounds the coefficients to a rational grid and increases the constant by \(-999999P(0)/1000000\). The new origin value is \(P(0)/1000000<0\). In dimensions three and four, contact radii from the Cohn–Gonçalves deposit supply interpolation locations. The system prescribes a small negative value at zero, a positive value and unit derivative near the crossing, and small positive values with zero derivative at the old contacts. Rational rounding is followed by a new exact verification of all signs. The old approximate contacts need satisfy no exact algebraic equations for the new proof. [Planar search](search/routeA_d2/src/adaptive_exchange_highd.cpp) · [Planar reconstruction](search/planar_exchange/lift.py) · [Hermite interpolation](search/hermite/compact.py)

For each final polynomial the rational isolating interval has width exactly \(10^{-34}\) in \(t\). The polynomial is strictly negative at the left endpoint and strictly positive at the right. Its derivative is strictly positive throughout the interval, so the root there is unique and simple. A finite cover and a separate infinite-ray test exclude every later sign change.

The first verifier computes the Laguerre coefficients directly and uses exact oriented interval Horner estimates. The second constructs the basis by an independent recurrence, bounds the polynomial in Bernstein coordinates and checks the derivative bound. Both check the comparison thresholds and the conversion to squared radius. Primary and independent verification took 0.86/1.46 s, 3.01/4.39 s and 7.34/10.29 s for dimensions 2, 3 and 4. [Primary verifier](route_a/verify.py) · [Independent verifier](route_a/audit_verify.py) · [Exact outputs](evidence/routeA-exact/)

| \(d\) | \(\deg P\) | Isolated last root, open interval | Certified \(U_d\) as an exact fraction |
|---:|---:|---|---|
| 2 | 128 | (3.5907233320026900280436675997908123, 3.5907233320026900280436675997908124) | 1142962735127257867015021216247217 / 2000000000000000000000000000000000 |
| 3 | 112 | (4.9530471230328869777683719407601277, 4.9530471230328869777683719407601278) | 788301932997775042522378380392571 / 1000000000000000000000000000000000 |
| 4 | 144 | (5.8626200162015797407654692372872721, 5.8626200162015797407654692372872722) | 933064955047968935025705971915667 / 1000000000000000000000000000000000 |

## The kernel certificate on the entire ray

Write \(A/D=t_0\) for the upper endpoint in lowest terms. For each integral polynomial \(P\), the stored integer polynomials \(H,K,R\) satisfy an exact coefficient identity
\[
cP(t)=s_H H(t)^2 + s_K(Dt-A)K(t)^2 +s_R R(t).
\]
The scale factors \(c,D\) are strictly positive. The three multipliers \(s_H,s_K,s_R\) and every monomial coefficient of \(R\) are nonnegative. For \(t\ge A/D\ge0\), each term on the right is therefore nonnegative. Lean checks the coefficient-list equality, the signs of the constants and residual coefficients, and the strict negativity of the constant term of \(P\). The generator uses approximate complex roots to propose square coefficients. The kernel verifies the complete multiplication identity over the resulting integer lists. [Soundness lemma](lean_proof/HighD/PositiveSquares.lean) · [Independent SOS reconstruction check](route_a/check_sos_data.py)

For the rational conversion use the lower bound \(3.141592653589793238462643383279502884197169399375105820974944<\pi\). The Lean proof uses 108 nested radicals, validated with integer square-root inequalities. A rational inequality then gives \(A/(2\pi D)\le U_d\). In each dimension the named upper bound is unconditional. [Certified lower bound on π](lean_proof/HighD/RoutePi.lean) · [Rounding lemma](lean_proof/HighD/RouteBound.lean) · [Public theorems](lean_proof/HighD/Main.lean)

## Comparison with earlier witnesses

In dimension two, twelve positive rational quadrature weights exclude a last sign change at or below \(t=3593/1000\) for every nonzero admissible degree-22 even-Laguerre expansion. This comparison covers both historical degree-22 constructions, including the unavailable original NeuralCert coefficient file. The certified left endpoint of the later degree-26 witness improves the comparison further. [Degree-22 exact quadrature](comparison/degree22.py) · [Frozen degree-26 data](data/witness.json)

For dimensions three and four, use distinct rational nodes \(q_1<\dots<q_N\) and solve for weights satisfying \(L_{2j}(0)=\sum_k w_k L_{2j}(q_k)\) for all \(0\le j<N\), using the dimension-specific parameter. A verified interval solve encloses the exact solution of the rational system and proves all weights strictly positive. The least nodes are \(4953047123032886977768372940770127777/10^{36}\) and \(5862620016201579740775469337287272149/10^{36}\). If \(P(0)\le0\) and \(P\ge0\) on the ray beginning at the least node, the moment identity forces every \(P(q_k)=0\). Each interior zero has multiplicity at least two, giving total multiplicity at least \(2N-1\). For \(N=56,72\) this exceeds the corresponding maximum degrees 110 and 142. The old class must therefore cross strictly above the least node. The new cutoff is strictly below it in each case. These comparisons concern the indicated finite spans. Their separate Arb checks are reproducible from the rational nodes and are independent of the Lean upper-bound proofs. [Comparison code](comparison/prior_degrees.py) · [Certified interval results](evidence/routeA-comparison/compare.log)

To reproduce all margins as exact rationals, run `python3 comparison/records.py`. For the actual-witness comparison it subtracts \(U_d\) from the earlier lower threshold divided by \(2\pi_{\rm upper}\). The π enclosure follows from alternating rational arctangent bounds and Machin’s identity. For the printed-cutoff comparison it squares the published decimal radius and subtracts \(U_d\). [Complete fraction table](evidence/routeA-comparison/records.tsv)

In dimension 2, the new bound reduces the squared radius by more than 1.4797 × 10⁻⁴ relative to the earlier degree-26 witness. Relative to the square of Roeling’s published radius cutoff 0.756206237, the decrease is approximately 3.665 × 10⁻⁴. The original degree-22 coefficients were unavailable in the sources surveyed, so this last figure compares the printed cutoff.

Dimensions 3 and 4 give precision improvements over the strongest high-precision constructions identified in the survey. The degree-112 and degree-144 witnesses improve squared radius by more than 1.5915 × 10⁻²⁵ and 1.5915 × 10⁻²¹, respectively, against rigorous lower thresholds for the earlier finite-degree classes. Lean proves the new unconditional upper bounds. Independent exact arithmetic isolates each new last sign-changing root in an interval of width 10⁻³⁴ in the variable t = 2π‖x‖², and the separate quadrature computations establish the comparisons.

## Kernel replay and adversarial checks

The authoritative build began with empty project build artifacts and reused the pinned mathlib dependency cache. It ran on a single AMD EPYC 7513 socket with 32 physical cores, 64 hardware threads, 98,804,584 KiB reported RAM, Ubuntu 24.04.4 LTS and Lean 4.36.0. All 26 local modules passed a separate `leanchecker` invocation. The cumulative replay time was 356.47 seconds, with 235.56 seconds user CPU and 121.19 seconds system CPU. The maximum across the individual replay RSS measurements was 3,887,884 KiB. The build log includes import-style migration warnings. [Environment](evidence/routeA-full/environment.txt) · [Source manifest](evidence/routeA-full/sources.sha256) · [Negative tests](audit/route_a/AUDIT.md)

| Operation | Wall s | User s | System s | Peak KiB | Exit |
|---|---:|---:|---:|---:|---:|
| build | 147.04 | 263.79 | 16.95 | 4213188 | 0 |
| axioms | 2.17 | 1.19 | 1.04 | 3810540 | 0 |
| replay-HighD | 6.22 | 1.21 | 5.02 | 3413616 | 0 |
| replay-HighD.Bound | 5.89 | 1.19 | 4.71 | 3412996 | 0 |
| replay-HighD.Coefficients | 5.90 | 1.16 | 4.75 | 3407780 | 0 |
| replay-HighD.Data | 5.29 | 0.92 | 4.39 | 1440336 | 0 |
| replay-HighD.Fourier | 5.96 | 1.23 | 4.75 | 3418396 | 0 |
| replay-HighD.FourierBasic | 6.02 | 1.32 | 4.71 | 3413072 | 0 |
| replay-HighD.FourierFamily | 5.99 | 1.27 | 4.73 | 3419032 | 0 |
| replay-HighD.FourierRecurrence | 5.91 | 1.19 | 4.74 | 3409688 | 0 |
| replay-HighD.Main | 6.35 | 1.61 | 4.75 | 3501892 | 0 |
| replay-HighD.PositiveSquares | 5.91 | 1.17 | 4.74 | 3411824 | 0 |
| replay-HighD.Positivity | 5.45 | 0.99 | 4.48 | 1764548 | 0 |
| replay-HighD.RouteBound | 5.88 | 1.21 | 4.68 | 3410204 | 0 |
| replay-HighD.RouteCertificate | 5.99 | 1.28 | 4.72 | 3413112 | 0 |
| replay-HighD.RouteCertificateRay | 5.99 | 1.28 | 4.71 | 3414772 | 0 |
| replay-HighD.RouteDataD2 | 5.26 | 0.93 | 4.34 | 1316428 | 0 |
| replay-HighD.RouteDataD3 | 5.27 | 0.90 | 4.38 | 1315124 | 0 |
| replay-HighD.RouteDataD4 | 5.26 | 0.89 | 4.39 | 1315676 | 0 |
| replay-HighD.RoutePi | 6.87 | 2.10 | 4.78 | 3379660 | 0 |
| replay-HighD.SOSDataD2 | 5.32 | 0.94 | 4.39 | 1442276 | 0 |
| replay-HighD.SOSDataD3 | 5.32 | 0.91 | 4.43 | 1441188 | 0 |
| replay-HighD.SOSDataD4 | 5.32 | 0.97 | 4.36 | 1443272 | 0 |
| replay-HighD.Spec | 5.99 | 1.28 | 4.73 | 3355720 | 0 |
| replay-HighD.WinnerD2 | 72.11 | 67.14 | 4.96 | 3791044 | 0 |
| replay-HighD.WinnerD3 | 23.95 | 19.10 | 4.86 | 3696880 | 0 |
| replay-HighD.WinnerD4 | 119.78 | 114.77 | 5.01 | 3887884 | 0 |
| replay-HighD.WitnessPositivity | 13.27 | 8.60 | 4.68 | 3086016 | 0 |

### Verbatim axiom output

```text
'HighD.fourier_laguerre' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.fourier_evenLaguerre_sum' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.witness_selfDual' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.witness_origin_neg' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.witness_nonnegative' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.record_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD2.self_dual' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD2.negative_at_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD2.nonnegative' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.record_upper_d2' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD3.self_dual' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD3.negative_at_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD3.nonnegative' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.record_upper_d3' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD4.self_dual' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD4.negative_at_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.WinnerD4.nonnegative' depends on axioms: [propext, Classical.choice, Quot.sound]
'HighD.record_upper_d4' depends on axioms: [propext, Classical.choice, Quot.sound]
```

### Source attribution and review

The original normalization and root data are attributed in the literature survey. The README describes the AI roles and the status of the separate adversarial review. [Literature survey](BASELINE.md) · [Role disclosure](README.md)
