import HighD.WinnerD2
import HighD.WinnerD3
import HighD.WinnerD4
import HighD.Bound
import HighD.Coefficients
import HighD.WitnessPositivity

namespace HighD

open Polynomial
open scoped FourierTransform

/-- The coefficients are in increasing even Laguerre index. -/
def weight (m : ℕ) : ℚ := Data.weights[m]?.getD 0

noncomputable def witnessPolynomial : ℚ[X] := Positivity.poly Data.powers

noncomputable def witness : Space 2 → ℂ := radialGaussian 2 witnessPolynomial

set_option maxRecDepth 16384 in
set_option maxHeartbeats 8000000 in
private theorem power_coordinates :
    Coefficients.expansion 2 weight Data.weights.length = Data.powers := by
  decide +kernel

theorem witness_expansion : witnessPolynomial =
    ∑ m ∈ Finset.range Data.weights.length, C (weight m) * laguerre 2 (2*m) := by
  rw [← Coefficients.poly_expansion, power_coordinates]
  rfl

theorem witness_formula (x : Space 2) : witness x =
    ((witnessPolynomial.eval₂ (algebraMap ℚ ℝ) (2 * Real.pi * ‖x‖^2) *
      Real.exp (-Real.pi * ‖x‖^2) : ℝ) : ℂ) := rfl

theorem witness_selfDual : 𝓕 witness = witness := by
  unfold witness
  rw [witness_expansion]
  exact fourier_evenLaguerre_sum 2 _ weight id

theorem witness_origin_neg : (witness 0).re < 0 := by
  rw [witness_formula, Complex.ofReal_re]
  simpa [witnessPolynomial] using WitnessPositivity.origin_neg

theorem witness_nonnegative {t : ℝ} (ht : (Data.cutoff : ℝ) ≤ t) :
    0 ≤ witnessPolynomial.eval₂ (algebraMap ℚ ℝ) t := WitnessPositivity.ray_nonneg ht

/-- Rational upper bound on the square of the Cohn–Gonçalves constant in dimension two. -/
theorem record_upper : Aplus 2 ^ 2 ≤ (57162933910262291057 / 100000000000000000000 : ℝ) := by
  apply le_trans (bound_of_radial witnessPolynomial (t := (Data.cutoff : ℝ))
    (by norm_num [Data.cutoff]) witness_selfDual WitnessPositivity.origin_neg
    (fun _ ht => witness_nonnegative ht))
  apply (div_le_iff₀ (show 0 < 2 * Real.pi by positivity)).mpr
  norm_num [Data.cutoff]
  linarith [Real.pi_gt_d20]

/-- The reported bound falls strictly below the degree-22 comparison threshold. -/
theorem below_comparison_threshold :
    (57162933910262291057 / 100000000000000000000 : ℝ) < (3593/1000) / (2 * Real.pi) := by
  apply (lt_div_iff₀ (show 0 < 2 * Real.pi by positivity)).mpr
  linarith [Real.pi_lt_d20]

/-- Certified upper bound for the squared sign-uncertainty radius in dimension 2. -/
theorem record_upper_d2 : Aplus 2 ^ 2 ≤ (1142962735127257867015021216247217 / 2000000000000000000000000000000000 : ℝ) := by
  simpa only [RouteDataD2.upper, Rat.cast_div, Rat.cast_ofNat] using WinnerD2.upper_bound

/-- Certified upper bound for the squared sign-uncertainty radius in dimension 3. -/
theorem record_upper_d3 : Aplus 3 ^ 2 ≤ (788301932997775042522378380392571 / 1000000000000000000000000000000000 : ℝ) := by
  simpa only [RouteDataD3.upper, Rat.cast_div, Rat.cast_ofNat] using WinnerD3.upper_bound

/-- Certified upper bound for the squared sign-uncertainty radius in dimension 4. -/
theorem record_upper_d4 : Aplus 4 ^ 2 ≤ (933064955047968935025705971915667 / 1000000000000000000000000000000000 : ℝ) := by
  simpa only [RouteDataD4.upper, Rat.cast_div, Rat.cast_ofNat] using WinnerD4.upper_bound

end HighD
