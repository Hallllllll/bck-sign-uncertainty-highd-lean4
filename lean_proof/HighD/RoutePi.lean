import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

namespace HighD.RoutePi

private def upper (D : ℕ) : ℕ → ℕ
  | 0 => 0
  | n+1 => Nat.sqrt ((2*D + upper D n)*D) + 1

private theorem upper_sound (D : ℕ) (hD : 0 < D) (n : ℕ) :
    Real.sqrtTwoAddSeries 0 n ≤ (upper D n : ℝ) / D := by
  have hd : 0 < (D : ℝ) := by exact_mod_cast hD
  induction n with
  | zero => simp [Real.sqrtTwoAddSeries, upper]
  | succ n ih =>
    rw [Real.sqrtTwoAddSeries, Real.sqrt_le_left (by positivity), div_pow,
      le_div_iff₀ (sq_pos_of_pos hd)]
    calc
      (2 + Real.sqrtTwoAddSeries 0 n) * (D : ℝ)^2 ≤
        (2 + (upper D n : ℝ) / D) * (D : ℝ)^2 := by gcongr
      _ = (((2*D + upper D n)*D : ℕ) : ℝ) := by push_cast; field_simp
      _ ≤ (upper D (n+1) : ℝ)^2 := by
        exact_mod_cast (show (2*D + upper D n)*D ≤ (upper D (n+1))^2 by
          simpa [upper, pow_two] using (Nat.lt_succ_sqrt ((2*D + upper D n)*D)).le)

/-- A certified sixty-digit lower bound for conversion from t to squared radius. -/
theorem lower : 3.141592653589793238462643383279502884197169399375105820974944 < Real.pi := by
  let D : ℕ := 10^145
  let N : ℕ := 108
  let a : ℕ := 3141592653589793238462643383279502884197169399375105820974944
  let b : ℕ := 10^60
  have h : upper D N * (b*2^(N+1))^2 + D*a^2 ≤ 2*D*(b*2^(N+1))^2 := by decide +kernel
  apply Real.pi_lower_bound_start N
  simp only [Nat.cast_zero, Nat.cast_one, zero_div]
  refine (upper_sound D (by decide +kernel) N).trans ?_
  have hR : (upper D N : ℝ) * ((b : ℝ)*2^(N+1))^2 + (D : ℝ)*(a : ℝ)^2 ≤
      2*(D : ℝ)*((b : ℝ)*2^(N+1))^2 := by exact_mod_cast h
  have he : (3.141592653589793238462643383279502884197169399375105820974944 : ℝ) =
      (a : ℝ)/b := by norm_num [a,b]
  rw [he]
  have hD : 0 < (D : ℝ) := by norm_num [D]
  have hb : 0 < (b : ℝ) := by norm_num [b]
  rw [div_div, div_pow, le_sub_iff_add_le]
  field_simp
  nlinarith only [hR]

end HighD.RoutePi
