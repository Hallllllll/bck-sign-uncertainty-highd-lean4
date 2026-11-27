import HighD.Spec
import HighD.Fourier

namespace HighD

open MeasureTheory Polynomial
open scoped FourierTransform

/-- Convert a polynomial cutoff to the squared geometric-mean radius in the
full Fourier-pair class. Strict negativity at zero also witnesses nontriviality. -/
theorem bound_of_radial {d : ℕ} (p : ℚ[X]) {t : ℝ} (ht : 0 ≤ t)
    (hF : 𝓕 (radialGaussian d p) = radialGaussian d p)
    (h0 : p.eval₂ (algebraMap ℚ ℝ) 0 < 0)
    (htail : ∀ z : ℝ, t ≤ z → 0 ≤ p.eval₂ (algebraMap ℚ ℝ) z) :
    Aplus d ^ 2 ≤ t / (2 * Real.pi) := by
  have ho : (radialGaussian d p 0).re < 0 := by
    simpa [radialGaussian_apply] using h0
  have hn : radialGaussian d p ≠ 0 := by
    intro h
    rw [h] at ho
    simp at ho
  let r := Real.sqrt (t / (2 * Real.pi))
  have hr : r ∈ goodRadii (radialGaussian d p) := by
    refine ⟨Real.sqrt_nonneg _, ?_⟩
    intro x hx
    rw [radialGaussian_apply, Complex.ofReal_re]
    exact mul_nonneg (htail _ (radial_cutoff ht x hx)) (Real.exp_pos _).le
  have h := Aplus_sq_le_of_selfDual (continuous_radialGaussian d p)
    (integrable_radialGaussian d p) hn
    (fun x => by simp [radialGaussian_apply]) (fun _ => Complex.ofReal_im _)
    ho.le hF hr
  exact h.trans_eq (Real.sq_sqrt (div_nonneg ht (by positivity)))

end HighD
