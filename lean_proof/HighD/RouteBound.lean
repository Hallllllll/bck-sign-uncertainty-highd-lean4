import HighD.Bound

namespace HighD

/-- Round an integer-grid cutoff to a rational upper bound for the squared
radius, using a certified lower approximation to π. -/
theorem round_sq_cutoff {A D : ℤ} {u piLo : ℚ} (hD : 0 < D)
    (hu : 0 ≤ u) (hπ : (piLo : ℝ) ≤ Real.pi)
    (hround : (A : ℚ) ≤ 2 * piLo * u * (D : ℚ)) :
    ((A : ℝ)/D)/(2 * Real.pi) ≤ (u : ℝ) := by
  have hr : (A : ℝ) ≤ 2 * (piLo : ℝ) * (u : ℝ) * (D : ℝ) := by exact_mod_cast hround
  apply (div_le_iff₀ (show 0 < 2 * Real.pi by positivity)).mpr
  calc
    (A : ℝ) / D ≤ 2 * (piLo : ℝ) * (u : ℝ) :=
      (div_le_iff₀ (show 0 < (D : ℝ) by exact_mod_cast hD)).mpr hr
    _ ≤ 2 * Real.pi * (u : ℝ) :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hπ (by norm_num)) (by exact_mod_cast hu)
    _ = (u : ℝ) * (2 * Real.pi) := mul_comm _ _

end HighD
