import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Tactic

namespace HighD
open MeasureTheory Polynomial
open scoped FourierTransform

abbrev FourierSpace (d : ℕ) := EuclideanSpace ℝ (Fin d)

noncomputable def radialGaussianReal (d : ℕ) (p : ℚ[X]) (x : FourierSpace d) : ℝ :=
  p.eval₂ (algebraMap ℚ ℝ) (2 * Real.pi * ‖x‖ ^ 2) * Real.exp (-Real.pi * ‖x‖ ^ 2)

noncomputable def radialGaussian (d : ℕ) (p : ℚ[X]) (x : FourierSpace d) : ℂ :=
  radialGaussianReal d p x

theorem radialGaussian_apply (d : ℕ) (p : ℚ[X]) (x : FourierSpace d) :
    radialGaussian d p x =
      ((p.eval₂ (algebraMap ℚ ℝ) (2 * Real.pi * ‖x‖ ^ 2) * Real.exp (-Real.pi * ‖x‖ ^ 2) : ℝ) : ℂ) :=
  rfl

/-- Ordinary generalized Laguerre polynomial with α = d/2 - 1. Its leading
coefficient is (-1)^n/n!. The defining raising identity is
(n+1)L_{n+1} = (n+d/2-X)L_n + X L'_n, starting from L₀=1. -/
noncomputable def laguerre (d : ℕ) : ℕ → ℚ[X]
  | 0 => 1
  | n+1 => C (((n : ℚ)+1)⁻¹) *
      ((C ((n : ℚ) + d/2) - X) * laguerre d n + X * (laguerre d n).derivative)

@[simp] theorem laguerre_zero (d : ℕ) : laguerre d 0 = 1 := rfl
@[simp] theorem laguerre_one (d : ℕ) : laguerre d 1 = C ((d : ℚ)/2) - X := by
  simp [laguerre]

theorem continuous_radialGaussianReal (d : ℕ) (p : ℚ[X]) :
    Continuous (radialGaussianReal d p) := by
  unfold radialGaussianReal
  simp_rw [← eval_map]
  fun_prop

theorem continuous_radialGaussian (d : ℕ) (p : ℚ[X]) : Continuous (radialGaussian d p) :=
  Complex.continuous_ofReal.comp (continuous_radialGaussianReal d p)

namespace FourierAux
noncomputable def u {d : ℕ} (x : FourierSpace d) := 2 * Real.pi * ‖x‖ ^ 2
theorem u_nonneg {d : ℕ} (x : FourierSpace d) : 0 ≤ u x := by unfold u; positivity

theorem integrable_exp {d : ℕ} {c : ℝ} (hc : 0 < c) :
    Integrable (fun x : FourierSpace d => Real.exp (-c * u x)) := by
  by_contra hn
  apply (show (∫ x : FourierSpace d, Real.exp (-c * u x)) ≠ 0 from ?_) (integral_undef hn)
  have hb : 0 < c * (2 * Real.pi) := by positivity
  simpa only [u, ← mul_assoc, neg_mul] using
    (show (∫ x : FourierSpace d, Real.exp (-(c*(2*Real.pi)) * ‖x‖^2)) ≠ 0 by
      rw [GaussianFourier.integral_rexp_neg_mul_sq_norm hb]
      positivity)

theorem integrable_moment {d : ℕ} (n : ℕ) {c : ℝ} (hc : 0 < c) :
    Integrable (fun x : FourierSpace d => (u x)^n * Real.exp (-c * u x)) := by
  have hh : 0 < c/2 := by positivity
  let K : ℝ := n.factorial / (c/2)^n
  apply ((integrable_exp (d := d) hh).const_mul K).mono' (by unfold u; fun_prop)
  filter_upwards with x
  have hx := u_nonneg x
  have H := Real.pow_div_factorial_le_exp _ (mul_nonneg hh.le hx) n
  have H' : (u x)^n ≤ K * Real.exp (c/2 * u x) := by
    dsimp [K]
    rw [div_mul_eq_mul_div, le_div_iff₀ (pow_pos hh _)]
    rw [div_le_iff₀ (by exact_mod_cast Nat.factorial_pos n), mul_pow] at H
    linarith only [H, le_of_eq (mul_comm ((c/2)^n) ((u x)^n)),
      le_of_eq (mul_comm (Real.exp (c/2 * u x)) (n.factorial : ℝ))]
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  calc
    _ ≤ (K * Real.exp (c/2 * u x)) * Real.exp (-c * u x) := by gcongr
    _ = _ := by rw [mul_assoc, ← Real.exp_add]; congr 2; ring

/-- A single integrable bound, uniform in a bounded nonnegative polynomial argument. -/
theorem polynomial_bound {d : ℕ} (p : ℝ[X]) {M c : ℝ} (_hM : 0 ≤ M) (hc : 0 < c) :
    ∃ B : FourierSpace d → ℝ, Integrable B ∧ ∀ x z, 0 ≤ z → z ≤ M * u x →
      |p.eval z| * Real.exp (-c * u x) ≤ B x := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq =>
    obtain ⟨B,hB,hp⟩ := hp
    obtain ⟨D,hD,hq⟩ := hq
    refine ⟨_, hB.add hD, ?_⟩
    intro x z hz h
    rw [eval_add]
    calc
      _ ≤ (|p.eval z| + |q.eval z|) * _ := by gcongr; exact abs_add_le _ _
      _ ≤ _ := by rw [add_mul]; exact add_le_add (hp x z hz h) (hq x z hz h)
  | monomial n a =>
    refine ⟨_, (integrable_moment (d := d) n hc).const_mul (|a| * M^n), ?_⟩
    intro x z hz h
    simp only [eval_monomial, abs_mul, abs_pow, abs_of_nonneg hz]
    calc
      _ ≤ |a| * (M * u x)^n * _ := by gcongr
      _ = _ := by rw [mul_pow]; ring

end FourierAux
open FourierAux

theorem integrable_radialGaussianReal (d : ℕ) (p : ℚ[X]) :
    Integrable (radialGaussianReal d p) := by
  obtain ⟨B,hB,h⟩ := polynomial_bound (d := d) (p.map (algebraMap ℚ ℝ))
    (M := 1) (c := 1/2) (by norm_num) (by norm_num)
  apply hB.mono' (continuous_radialGaussianReal d p).aestronglyMeasurable
  filter_upwards with x
  specialize h x (u x) (u_nonneg x) (by simp)
  rw [show -(1/2 : ℝ) * u x = -Real.pi * ‖x‖^2 by unfold u; ring] at h
  simpa [radialGaussianReal, Real.norm_eq_abs, abs_mul, Real.abs_exp, u, eval_map] using h

theorem integrable_radialGaussian (d : ℕ) (p : ℚ[X]) : Integrable (radialGaussian d p) :=
  (integrable_radialGaussianReal d p).ofReal

end HighD
