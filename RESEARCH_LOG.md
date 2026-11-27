# Route A research log

The previous two-dimensional result uses a degree-26 even Laguerre expansion. Its certified squared-radius bound is 57162933910262291057/10²⁰. Route A compares against this particular witness as well as the earlier public bounds. All polynomial arguments below use t = 2π‖x‖².

## Finite-degree comparisons in dimensions three and four

The archived Cohn–Gonçalves contact radii suggest quadrature rules on the spans of the even Laguerre modes through degrees 110 and 142. To get a rigorous comparison, take two distinct rational nodes on opposite sides of each proposed radial contact in the t variable, including the first crossing. The construction of the nodes uses a fixed rational seed. The proof only requires the resulting rational nodes, so errors in the historical decimal coordinates cannot invalidate the conclusion.

For d = 3 there are 56 even modes and 56 nodes. For d = 4 there are 72 of each. In each dimension solve the square moment system with right side given by evaluating the even Laguerre modes at zero. Arb's interval solver at 1,000 decimal digits certifies invertibility and encloses the exact rational solution. Every weight is strictly positive. The least node is given below.

| d | Previous degree | Least quadrature node, denominator 10³⁶ |
|---:|---:|---:|
| 3 | 110 | 4953047123032886977768372940770127777 |
| 4 | 142 | 5862620016201579740775469337287272149 |

If a polynomial in the corresponding span is nonpositive at zero and nonnegative on the ray beginning at the least node, the moment identity forces it to vanish at every node. Each interior zero has even multiplicity. The total multiplicity is at least 111 in dimension three and 143 in dimension four, exceeding the respective degrees. Thus each nonzero admissible witness in the specified span has its final crossing strictly above the tabulated threshold. The EPYC run took 1.29 s wall, 1.27 s user and 0.02 s system, with peak RSS 59,508 KiB. [Reproduction code](comparison/prior_degrees.py) · [Interval results](evidence/routeA-comparison/compare.log) · [Timing record](evidence/routeA-comparison/compare.time)

The next even moment gives a diagnostic for the degree ladder. Subtracting the quadrature sum from the value at zero gives −201.761921304848907352760 in dimension three for mode 112, and −892.402594418349959129276 in dimension four for mode 144, with verified errors below 4.1×10⁻²². The negative signs allow a positive highest Laguerre coefficient to lower this residual. A primal candidate must still satisfy the sign condition on the entire ray. [Moment enclosures](evidence/routeA-comparison/next-moment/compare.log)

## Compact Hermite candidates

In each odd or even target dimension we added one even Laguerre mode to the old degree class. At the archived contact coordinates the interpolation specified a strictly positive value and zero derivative. At a trial cutoff below the old class threshold it specified a positive value and derivative one. The origin was strictly negative. The solve was rounded to rational weights with denominator dividing 10³²⁰. The new polynomials have strictly positive slack at the old contacts. Exact arithmetic verified their signs after rounding.

| Dimension | Degree | Certified cutoff in t | Rational squared bound in decimal | Lower bound on gain over prior actual squared radius, approximately |
|---:|---:|---:|---:|---:|
| 3 | 112 | 4.9530471230328869777683719407601278 | 0.788301932997775042522378380392571 | 1.5915653455E-25 |
| 4 | 144 | 5.8626200162015797407654692372872722 | 0.933064955047968935025705971915667 | 1.5915653464E-21 |

Independent verifiers checked the last crossing and the entire tail. A separate rational identity expresses the polynomial as two squares, the second multiplied by a positive multiple of t−t₀, plus a polynomial with nonnegative monomial coefficients. This identity permits a single kernel check for the entire ray. [Construction](search/hermite/compact.py) · [Square certificate generator](certificate/positive_squares.py)

## Planar exchange and the verification budget

The exchange search produced a degree-128 even-Laguerre polynomial. Increasing its constant coefficient by −999999/1000000 times its original value at zero preserves the strict origin sign. The re-expanded rational polynomial crosses zero in (3.5907233320026900280436675997908123, 3.5907233320026900280436675997908124). Its certified squared upper bound is 1142962735127257867015021216247217/2000000000000000000000000000000000. Relative to the frozen degree-26 bound, the exact decrease is 295943077987954124978783752783/2000000000000000000000000000000000. The decrease relative to that witness's actual squared radius exceeds 61982173312513860095960013945812481800479529627364284103457599312952126176498988194468129/418879020478639098461685784437267051226289253250014109463326000000000000000000000000000000000. Relative to the squared printed NeuralCert radius, the decrease is 733010628142470984978783752783/2000000000000000000000000000000000.

The 64, 128, 256 and 512 degree single-square perturbations all passed both exact verifiers. None beat the optimized exchange candidate. The concrete split-tail kernel times at degrees 64 and 128 were 108.36 and 244.68 seconds. At degree 256 the 900-second limit returned 124 after 900.16 seconds with peak RSS 4,955,828 KiB. The 512 case was verified in Python and was outside the subsequent full-bound kernel ladder. The named record uses the separate global rational square certificate. [Exchange reconstruction](search/planar_exchange/lift.py) · [Exact interval check](evidence/routeA-exact/d128-verify.log) · [Degree-ladder measurements](evidence/routeA-degree-budget/)

The separate 512-degree exchange refinement passed the solver’s sampled constraints but failed the full-ray sign condition. With coefficients rounded to 340 decimal places its polynomial is strictly negative at the rational point 11362470749015813/500000000000000. An exploratory Bernstein conversion had omitted powers of the homogenizing variable and initially produced a false positive. Correcting the conversion and evaluating the polynomial exactly excludes this candidate. The release’s three named witnesses were checked by separate interval verifiers and independently by exact square identities in Lean. The earlier degree-512 single-square construction passed both exact verifiers but gave a weaker planar bound. [Rejected exchange](search/planar_exchange/results/d512.log) · [Exact sign check](search/planar_exchange/results/exchange-counterexample2.log)

A second exact counterexample for the rejected degree-512 exchange is the simpler point t = 113/5. With the corrected Bernstein transformation, the tested degree-256 exchange had a certified tail from t = 3.5910, and its lifted crossing near t = 3.59080930 was above the selected degree-128 cutoff. [Counterexample at 113/5](search/routeA_d2/raw/d512/d512-negative-t22p6.json) · [Corrected degree-256 check](search/routeA_d2/raw/d256/d256-tail-corrected.json) · [Search measurements](search/routeA_d2/benchmarks/MEASUREMENTS.tsv)
