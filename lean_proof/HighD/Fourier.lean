import HighD.FourierFamily
import HighD.FourierRecurrence

/-! # Euclidean Fourier transform of ordinary generalized Laguerre modes

The radial variable is t = 2π‖x‖² and the Gaussian factor is exp(-t/2).
The degree n mode uses the ordinary generalized Laguerre polynomial with
parameter α = d/2 - 1. On 0 < a < 2, Fourier transformation carries the
generating Gaussian at a to the Gaussian at 2-a. Differentiating this identity
n times and evaluating at the fixed point a=1 gives the eigenvalue (-1)^n.
-/

namespace HighD
open MeasureTheory Polynomial FourierAux Set Filter
open scoped FourierTransform Topology

private theorem fourier_scale {d : ℕ} (c : ℂ) (f : FourierSpace d → ℂ) :
    𝓕 (fun x => c * f x) = fun w => c * 𝓕 f w :=
  VectorFourier.fourierIntegral_const_smul 𝐞 volume (innerₗ (FourierSpace d)) f c

private theorem base_mode (d : ℕ) {a : ℝ} (ha : 0 < a) (hh : a < 2) (w : FourierSpace d) :
    𝓕 (mode d 0 a) w = mode d 0 (2-a) w := by
  let b := Real.pi * (2-a) / a
  have hsub : 0 < 2-a := by linarith
  have hb : 0 < b := by dsimp [b]; positivity
  have hs (q : ℝ) (hq : q ≠ 0) (x : FourierSpace d) :
      -rate q * u x = -(Real.pi*(2-q)/q)*‖x‖^2 := by
    unfold rate u
    field_simp
  have hfun : mode d 0 a = fun x : FourierSpace d =>
      (↑(a ^ exponent d 0) : ℂ) * Complex.exp (-(b : ℂ) * ‖x‖^2) := by
    funext x
    simp [mode, family, hs a ha.ne', b, Complex.ofReal_exp]
  rw [hfun, fourier_scale]
  dsimp only
  rw [fourier_gaussian_innerProductSpace (show 0 < (b:ℂ).re from hb)]
  have hrat : Real.pi / b = a/(2-a) := by dsimp [b]; field_simp
  have hpow : a ^ exponent d 0 * (Real.pi / b) ^ ((d:ℝ)/2) = (2-a)^exponent d 0 := by
    rw [hrat, Real.div_rpow ha.le hsub.le]
    simp only [exponent, Nat.cast_zero, add_zero, Real.rpow_neg ha.le, Real.rpow_neg hsub.le]
    field_simp [ne_of_gt (Real.rpow_pos_of_pos ha ((d:ℝ)/2)),
      ne_of_gt (Real.rpow_pos_of_pos hsub ((d:ℝ)/2))]
  have hex : -(Real.pi^2) * ‖w‖^2 / b = -rate (2-a)*u w := by
    rw [hs _ hsub.ne']
    dsimp [b]
    field_simp
    ring
  rw [show (↑Real.pi / (b:ℂ)) = ↑(Real.pi/b) by push_cast; rfl]
  simp only [finrank_euclideanSpace, Fintype.card_fin]
  rw [show ((d:ℂ)/2) = ↑((d:ℝ)/2) by push_cast; rfl,
    ← Complex.ofReal_cpow (div_nonneg Real.pi_pos.le hb.le)]
  rw [show -(Real.pi:ℂ)^2 * (‖w‖:ℂ)^2 / b = ↑(-(Real.pi^2) * ‖w‖^2 / b) by push_cast; rfl,
    hex, ← Complex.ofReal_exp]
  simp only [mode, family, laguerre_zero, Polynomial.map_one, eval_one, mul_one]
  rw [← mul_assoc, ← Complex.ofReal_mul, hpow, Complex.ofReal_mul]

private theorem mode_reflection (d n : ℕ) {a : ℝ} (ha : 0 < a) (hh : a < 2) (w : FourierSpace d) :
    𝓕 (mode d n a) w = (-1:ℂ)^n * mode d n (2-a) w := by
  induction n generalizing a with
  | zero => simpa using base_mode d ha hh w
  | succ n ih =>
    have hloc : (fun t => 𝓕 (mode d n t) w) =ᶠ[𝓝 a]
        (fun t => (-1:ℂ)^n * mode d n (2-t) w) := by
      filter_upwards [Ioo_mem_nhds ha hh] with t ht using ih ht.1 ht.2
    have hL := (fourier_deriv_mode d n w ha hh).congr_of_eventuallyEq hloc.symm
    have hR := (((mode_deriv d n w (a := 2-a) (by linarith)).scomp a
      ((hasDerivAt_const a (2:ℝ)).sub (hasDerivAt_id a))).const_mul ((-1:ℂ)^n))
    have H := hL.unique hR
    simp only [zero_sub, Complex.real_smul, Complex.ofReal_neg, Complex.ofReal_one,
      neg_one_mul] at H
    apply mul_left_cancel₀ (show -((n:ℂ)+1) ≠ 0 by exact neg_ne_zero.mpr (by exact_mod_cast (Nat.succ_ne_zero n)))
    rw [pow_succ]
    linear_combination H

private theorem mode_one (d n : ℕ) : mode d n 1 = radialGaussian d (laguerre d n) := by
  funext x
  have h : -rate 1 * u x = -Real.pi * ‖x‖^2 := by unfold rate u; ring
  unfold mode family
  rw [h]
  simp [radialGaussian, radialGaussianReal, u, eval_map]

/-- Fourier eigenvalue of the degree n mode in mathlib's exp(-2πi⟪x,w⟫) convention. -/
theorem fourier_laguerre (d n : ℕ) :
    𝓕 (radialGaussian d (laguerre d n)) = fun x => (-1 : ℂ)^n * radialGaussian d (laguerre d n) x := by
  funext w
  simpa only [show (2:ℝ)-1=1 by norm_num, mode_one] using
    mode_reflection d n (a := 1) (by norm_num) (by norm_num) w

theorem radialGaussian_C_mul (d : ℕ) (c : ℚ) (p : ℚ[X]) :
    radialGaussian d (C c * p) = fun x => (c:ℂ) * radialGaussian d p x := by
  funext x
  simp [radialGaussian, radialGaussianReal, mul_assoc]

theorem radialGaussian_add (d : ℕ) (p q : ℚ[X]) :
    radialGaussian d (p+q) = fun x => radialGaussian d p x + radialGaussian d q x := by
  funext x
  simp [radialGaussian, radialGaussianReal, add_mul]

/-- Any finite rational combination of even Laguerre modes is self-dual. -/
theorem fourier_evenLaguerre_sum (d : ℕ) {ι : Type*} (s : Finset ι) (a : ι → ℚ) (k : ι → ℕ) :
    𝓕 (radialGaussian d (∑ i ∈ s, C (a i) * laguerre d (2 * k i))) =
      radialGaussian d (∑ i ∈ s, C (a i) * laguerre d (2 * k i)) := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    have hz : radialGaussian d 0 = 0 := by funext x; simp [radialGaussian, radialGaussianReal]
    rw [hz]
    funext w
    simp [Real.fourier_eq]
  | insert i s hi ih =>
    have hadd {f g : FourierSpace d → ℂ} (hf : Integrable f) (hg : Integrable g) :
        𝓕 (fun x => f x + g x) = fun w => 𝓕 f w + 𝓕 g w :=
      VectorFourier.fourierIntegral_add (L := innerₗ (FourierSpace d))
        Real.continuous_fourierChar (continuous_fst.inner continuous_snd) hf hg
    rw [Finset.sum_insert hi, radialGaussian_add, hadd (integrable_radialGaussian d _)
      (integrable_radialGaussian d _)]
    rw [ih, radialGaussian_C_mul, fourier_scale, fourier_laguerre, pow_mul]
    simp

end HighD

#print axioms HighD.integrable_radialGaussian
#print axioms HighD.fourier_laguerre
#print axioms HighD.fourier_evenLaguerre_sum
