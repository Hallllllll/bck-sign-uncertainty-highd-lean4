# Third-party provenance

Apache-2.0 covers the original project material. Third-party material keeps its own terms and attribution.

| Material | Provenance |
| --- | --- |
| `baseline/cg-*-radii.txt` | Selected numerical rows from Henry Cohn and Felipe Gonçalves, MIT Open Scholarship deposit [hdl:1721.1/118165](https://hdl.handle.net/1721.1/118165). The upstream file, catalog checksum, extraction scope and interpretation are recorded in [BASELINE.md](BASELINE.md). These rows are attributed to the deposit authors. |
| `baseline/neuralcert-d2-replay.json` | Locally generated numerical replay inputs from the workflow at [NeuralCert revision 20ccb5c](https://github.com/mproeling/neuralcert/tree/20ccb5cdc3eab5b397c66c80a698ad24c05813f8). The JSON records emitted numerical values. |
| Lean and mathlib | Build dependencies fetched outside Git. The toolchain and transitive revisions are pinned in [lean-toolchain](lean_proof/lean-toolchain) and [lake-manifest.json](lean_proof/lake-manifest.json). See the [Lean license](https://github.com/leanprover/lean4/blob/v4.36.0/LICENSE) and [mathlib license](https://github.com/leanprover-community/mathlib4/blob/fc4f59e577feb1a4956671bc04ac18aaaf8cd842/LICENSE), and the license files distributed with each dependency. |
| python-flint | Optional for the independent exact verifier and required for Arb comparisons. CI installs a pinned build from PyPI. See [python-flint licensing](https://github.com/flintlib/python-flint/blob/0.9.0/LICENSE). |
