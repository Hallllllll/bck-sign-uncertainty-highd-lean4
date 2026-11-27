# Coordinator audit of the three formal bounds

The coordinator compared every project source hash with the manifest written before the authoritative build, inspected all 18 axiom queries and all 26 replay logs, and checked that each proof uses the Euclidean Fourier transform and the radial variable \(2\pi\|x\|^2\). The admissible set in `HighD.Spec` includes both origin and eventual-sign conditions on the function and its Fourier transform. The concrete eigenfunctions have strictly negative origin. The tail lemmas are valid over an unbounded real ray. Each public theorem quantifies over the full uncertainty constant through the admissibility lemma. [Specification](../../lean_proof/HighD/Spec.lean) · [Unconditional theorem statements](../../lean_proof/HighD/Main.lean)

For each dimension the exact normalized Laguerre weights, power coefficients and reduced cutoff of the solver-free certificate agree with those in the rational sum-of-squares identity. Both generated Lean data modules can be reconstructed byte for byte. The primary checker and independent Bernstein checker test root signs, uniqueness, the entire positive tail, strict origin sign and the upper-bound conversion. All three exact identities can also be checked directly by integer multiplication. [Exact verification evidence](../../evidence/routeA-exact/) · [Source and evidence checker](check.py)

### Controlled mutations

In three isolated copies of the complete project, the coordinator made the highest even-Laguerre weight negative. Each build failed at the `coordinates` theorem. A second mutation decreased the cutoff numerator by one with the original reduced denominator held fixed. Exact integer evaluation confirmed that the polynomial is strictly negative at the changed cutoff. Each build failed at `square_identity`. After restoring the source, the harness removed the concrete witness module's compiled results and rebuilt it. Each restored source matched the canonical SHA-256 and each complete build exited 0. Times below are wall seconds. The measured table contains user and system CPU times and peak RSS for every case. [Reproduction harness](../../verification/negative-replay.sh) · [Full measurements](negative/metrics.tsv)

| Dimension | Highest weight, exit 1 | Lower cutoff, exit 1 | Restored build, exit 0 |
|---:|---:|---:|---:|
| 2 | 38.87 | 46.86 | 76.95 |
| 3 | 22.94 | 9.15 | 26.47 |
| 4 | 64.87 | 81.34 | 118.69 |

Run `PYTHONDONTWRITEBYTECODE=1 python3 audit/route_a/check.py` from the extracted release. Its checks cover the compiled Lean sources, dynamic-code shortcuts in the Python verifiers, evidence hashes, proof failure locations and sensitive path or credential patterns. Raw timings are preserved. Copies of logs in the release use relative labels in place of machine-specific absolute build paths.

### Independent source review, 27 November 2026

Gemini 4 Neon in the web app’s Task mode reviewed 15 Lean files covering the definition of the constant, the radial witness implication, the four Fourier modules, integral certificate machinery, the ray and π lemmas, the three witness proofs and the public theorem statements. The review also included this audit summary, the recorded axiom and replay results and the proposed README. The reviewer accepted the Euclidean normalization and the definition of the squared constant, and found no proof bypass in the supplied proof chain. It reported no blocking issue. This was a static review. The remaining 11 Lean modules, Python verifiers and quadrature inputs were outside its scope.

The reviewer requested five editorial clarifications. The README now identifies the comparison class in each row, attributes the degree-26 witness to this project, describes the public theorems as inequalities proved using explicit witnesses, credits the external exact verifiers for root isolation and states the scope of the independent review. Task mode offered no separate reasoning-effort selector.

The deterministic publication audit by GPT-6.2 Sol at medium effort checked all 26 project modules, the original 315-file release against its reference tree, the final witness evidence and the sanitization rules. The three named witnesses and their manifest entries matched. The input ZIP omitted one exploratory degree-256 seed. Its recovered source, `d256-refined-seed.json`, matches the SHA-256 in `d256-tail-corrected.json` and accompanies this publication. The recorded clean build, individual kernel replays and mutation tests are documented above.
