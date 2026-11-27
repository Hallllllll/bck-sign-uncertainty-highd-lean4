# Last crossings with the deposited decimal contacts

The Arb verification uses every digit in the MIT deposit for the prescribed contact radii in d=3, k=27 and d=4, k=32–35. It treats these public decimals as exact rational radii and evaluates tᵢ=2πρᵢ² in Arb. This certifies the real witnesses defined by the deposited decimal contacts directly. The authors' underlying unprinted radii remain unidentified, and the deposit gives no rigorous enclosure for those hidden values.

[The checker](verify_deposited.py) fixes the top even Laguerre weight to +1 and uses a verified Hermite solve over real balls, imposing P(0)=0 and P(tᵢ)=P′(tᵢ)=0. Nonsingularity from the verified solve gives a unique solution at the exact data. Deflation by t and (t−tᵢ)² uses these identities, with Arb enclosures propagated through the quotient coefficients. Strict opposite endpoint signs give a crossing. Interval Bernstein subdivision of the transformed ray gives a single Descartes root with multiplicity, proving a simple negative-to-positive last crossing and a nonnegative tail including all later contacts.

[The recorded run](deposited-roots.txt) gives exact rational brackets in r of width 3×10⁻⁷⁰ and Arb balls for the corresponding endpoints in t. For each t bound, use the lower edge of the lower ball and the upper edge of the upper ball. The d=4, k=35 witness remains the strongest of the checked deposited entries. It has r≈0.965952874134120962825205644863 and t≈5.862620016201579740775469337287.

Reproduce with Python 3 and python-flint 0.9.0 using python3 verify_deposited.py in this directory. The calculation sets Arb to 500 decimal digits. The arithmetically distinct d=2 code replay and the conditional enclosures for the unavailable original d=2 witnesses are in BASELINE.md.
