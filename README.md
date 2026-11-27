# Upper bounds for positive sign uncertainty in dimensions 2, 3 and 4

Under the Euclidean Fourier normalization with kernel \(e^{-2\pi i x\cdot\xi}\), this repository proves three unconditional upper bounds on \(A_+(d)^2\), the square of the Bourgain–Clozel–Kahane / Cohn–Gonçalves positive sign uncertainty constant. Each decimal in the third column is an exact terminating rational. The fourth column gives a conservative lower bound on the improvement in squared radius over the earlier witness or degree class.

| Dimension | Polynomial degree | Proved upper bound on \(A_+(d)^2\) | Improvement in squared radius (earlier witness or degree class) |
|---:|---:|---:|---:|
| 2 | 128 | 0.5714813675636289335075106081236085 | > 0.00014797153899397705 vs the previous degree-26 witness |
| 3 | 112 | 0.788301932997775042522378380392571 | > 1.5915653454 × 10⁻²⁵ vs the degree-110 class |
| 4 | 144 | 0.933064955047968935025705971915667 | > 1.5915653464 × 10⁻²¹ vs the degree-142 class |

The public theorems are `HighD.record_upper_d2`, `HighD.record_upper_d3` and `HighD.record_upper_d4`. Each bound follows from an explicit radial Fourier eigenfunction with eigenvalue +1, a strictly negative value at the origin and a certified nonnegative tail. The Lean statements use integer ratios. [Theorem statements](lean_proof/HighD/Main.lean) · [Complete rational comparison table](evidence/routeA-comparison/records.tsv)

### Which earlier results are improved?

Cohn and Gonçalves reported upper radii of 0.756207, 0.887864 and 0.965953 in dimensions 2, 3 and 4. Roeling subsequently reported 0.756206237 in dimension 2. The planar result improves the squared radius of this project's earlier degree-26 witness by more than 1.4797 × 10⁻⁴. Its earlier Lean theorem `HighD.record_upper` gives the squared cutoff 0.57162933910262291057. Compared with the square of Roeling’s printed cutoff, the decrease is approximately 3.665 × 10⁻⁴. The survey did not locate Roeling's original coefficient file. [Earlier Lean theorem](lean_proof/HighD/Main.lean) · [Roeling](https://arxiv.org/html/2609.30296v1)

In dimensions 3 and 4, the principal contribution is the unconditional Lean certification of a precision improvement. Positive quadrature certificates give rigorous lower thresholds for every admissible nonzero even-Laguerre polynomial through degrees 110 and 142, respectively. These classes cover the strongest constructions identified in the Cohn–Gonçalves deposit. The degree-112 and degree-144 witnesses improve on those thresholds in squared radius by more than 1.5915 × 10⁻²⁵ and 1.5915 × 10⁻²¹, respectively. The quadrature comparisons use a separate rigorous interval calculation. The literature survey is dated 27 November 2026. [Cohn–Gonçalves](https://doi.org/10.1007/s00222-019-00875-4) · [Deposited contact data](https://hdl.handle.net/1721.1/118165) · [Literature and reconstruction details](BASELINE.md)

### Last sign-changing roots

With \(t=2\pi\|x\|^2\), write the witness as \(f(x)=P(t)e^{-t/2}\). Each pair below isolates the last sign-changing root of \(P\) in an open interval of width \(10^{-34}\). Two external solver-free exact verifiers confirm opposite endpoint signs, a strictly positive derivative throughout the interval and nonnegativity on the ray starting at the right endpoint. Lean uses that endpoint as its rational cutoff.

| Dimension | Left endpoint | Right endpoint |
|---:|---:|---:|
| 2 | 3.5907233320026900280436675997908123 | 3.5907233320026900280436675997908124 |
| 3 | 4.9530471230328869777683719407601277 | 4.9530471230328869777683719407601278 |
| 4 | 5.8626200162015797407654692372872721 | 5.8626200162015797407654692372872722 |

The degree-128 planar witness uses an exchange linear program and a rational adjustment of its constant coefficient. Degrees 64, 128, 256 and 512 were also reached by an explicit square perturbation. All four perturbations passed exact verification. The 256-degree split-tail Lean benchmark reached its 900-second budget. Dimensions three and four use Hermite interpolation at contact coordinates followed by exact sign verification. All three named bounds use one rational polynomial identity on the entire ray. [Proof and computational evidence](PROOF.md) · [Research log](RESEARCH_LOG.md)

### Archived release

Version 1.0.0 is archived on Zenodo. [Version DOI 10.5281/zenodo.24590366](https://doi.org/10.5281/zenodo.24590366)

### Reproducing the results

The Lean project pins Lean 4.36.0 and mathlib commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. From the repository root on Linux with elan, GNU time, util-linux and tmux installed, obtain the mathlib objects, then run the full check. The script requires a fresh output directory, preserves any existing project build, and records the sources, toolchain, wall time, CPU times and maximum resident memory for each operation.

```sh
(cd lean_proof && lake exe cache get)
bash verification/check.sh replay-evidence
python3 verification/metrics.py replay-evidence
```

For a quick independent arithmetic replay, use Python 3.11 or later. The primary verifier uses the standard library. Python-FLINT 0.9.0 accelerates exact integer shifts in the second verifier and supplies Arb for the independent quadrature comparisons. Each input below is also sufficient to regenerate its Lean coefficient data.

```sh
sh evidence/routeA-exact/replay-final.sh exact-replay
python3 comparison/records.py
python3 comparison/degree22.py
python3 comparison/prior_degrees.py
```

The authoritative clean build took **147.04 s**. All 26 local modules passed individual kernel replay, taking **356.47 s** in total. The clean build used 263.79 s user CPU and 16.95 s system CPU, with peak RSS 4,213,188 KiB. Six deliberate corruptions failed during compilation and each of the three restored projects built successfully. [Full per-module table](evidence/routeA-full/metrics.tsv) · [Verbatim axioms](evidence/routeA-full/axioms.log) · [Adversarial checks](audit/route_a/AUDIT.md)

### Attribution and review status

The radial Laguerre method, normalization and original constructions build on Bourgain–Clozel–Kahane and Cohn–Gonçalves. GPT-6.2 Astra at ultra effort coordinated the search and integrated the mathematical and Lean results. GPT-6.2 Astra at high effort developed integral Laguerre certificate lemmas. GPT-6.2 Sol at low effort audited the literature and produced the exact data and independent verifiers. DeepSeek V4.1 Flash 1017 at max effort ran search and refinement experiments. The coordinator performed the recorded mutation builds. Gemini 4 Neon in the web app’s Task mode copyedited the README and proof exposition. The coordinator checked its six proposed passages against the formal statements and evidence. In a subsequent Task, Gemini reviewed the core Lean definitions, Fourier bridge, certificate soundness, witness proofs and README against the supplied evidence. Its static review found no blocking issue. The build and replay measurements come from the recorded kernel runs. [Scope and findings](audit/route_a/AUDIT.md) [Bourgain–Clozel–Kahane](https://doi.org/10.5802/aif.2552) · [Citation metadata](CITATION.cff)
