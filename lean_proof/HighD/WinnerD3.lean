import HighD.RoutePi
import HighD.RouteBound
import HighD.PositiveSquares
import HighD.RouteDataD3
import HighD.SOSDataD3

namespace HighD.WinnerD3

open RouteCertificate RouteDataD3 SOSDataD3
open scoped FourierTransform

set_option maxRecDepth 32768
set_option maxHeartbeats 0

theorem coordinates : expand 3 weights = powers := by decide +kernel

theorem square_identity : axpy left powers [] = sos sh sk sr A D H K R := by decide +kernel

theorem residual_nonnegative : nonneg R = true := by decide +kernel

theorem origin : powers.headD 0 < 0 := by decide +kernel

noncomputable def witness := radialGaussian 3 (polynomial powers)

theorem self_dual : 𝓕 witness = witness := selfDual coordinates

theorem polynomial_origin : value powers 0 < 0 :=
  (show ∀ t : List ℤ, t.headD 0 < 0 → value t 0 < 0 by
    intro t h
    cases t with
    | nil => simp at h
    | cons c cs => simpa using h) powers origin

theorem negative_at_zero : (witness 0).re < 0 := by
  rw [witness, radialGaussian_apply, Complex.ofReal_re]
  simp only [norm_zero, zero_pow (by decide : 2 ≠ 0), mul_zero, Real.exp_zero, mul_one]
  change value powers 0 < 0
  exact polynomial_origin

theorem nonnegative {z : ℝ} (hz : (A : ℝ) / D ≤ z) : 0 ≤ value powers z :=
  sos_nonnegative (by decide +kernel : 0 < left) (by decide +kernel : 0 ≤ sh)
    (by decide +kernel : 0 ≤ sk) (by decide +kernel : 0 ≤ sr) (by decide +kernel : 0 < D)
    (by decide +kernel : 0 ≤ A) residual_nonnegative square_identity hz

theorem upper_bound : Aplus 3 ^ 2 ≤ (upper : ℝ) := by
  have hd : 0 < D := by decide +kernel
  have ht : 0 ≤ (A : ℝ)/D := div_nonneg (by exact_mod_cast (show 0 ≤ A by decide +kernel))
    (by exact_mod_cast hd.le)
  have h := bound_of_radial (polynomial powers) ht self_dual polynomial_origin (fun z hz => nonnegative hz)
  let lo : ℚ := 3.141592653589793238462643383279502884197169399375105820974944
  have hπ : (piLower : ℝ) ≤ Real.pi := by
    have hp : piLower ≤ lo := by decide +kernel
    have hh : (piLower : ℝ) ≤ (lo : ℝ) := by exact_mod_cast hp
    have hc : (lo : ℝ) = 3.141592653589793238462643383279502884197169399375105820974944 := by norm_num [lo]
    exact (hh.trans_eq hc).trans RoutePi.lower.le
  exact h.trans (round_sq_cutoff hd (by decide +kernel : 0 ≤ upper) hπ (by decide +kernel))

end HighD.WinnerD3
