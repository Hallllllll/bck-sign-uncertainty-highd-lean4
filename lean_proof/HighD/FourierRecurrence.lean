import HighD.FourierBasic

namespace HighD
open Polynomial

theorem laguerre_raise (d n : ℕ) :
    C ((n:ℚ)+1) * laguerre d (n+1) =
      (C ((n:ℚ)+(d:ℚ)/2) - X) * laguerre d n + X * (laguerre d n).derivative := by
  rw [laguerre, ← mul_assoc, ← C_mul, mul_inv_cancel₀ (by positivity), C_1, one_mul]

private theorem laguerre_derivative_step (d n : ℕ)
    (h : X * (laguerre d n).derivative.derivative + (C ((d:ℚ)/2)-X) * (laguerre d n).derivative +
      C (n:ℚ) * laguerre d n = 0) :
    (laguerre d (n+1)).derivative = (laguerre d n).derivative - laguerre d n := by
  have hD := congrArg derivative (laguerre_raise d n)
  simp only [derivative_mul, derivative_sub, derivative_C, derivative_one, derivative_X,
    zero_mul, zero_add, zero_sub, neg_one_mul, one_mul, map_add, map_one] at hD
  apply mul_left_cancel₀ (C_ne_zero.mpr (show (n:ℚ)+1 ≠ 0 by positivity))
  simp only [map_add, map_one]
  linear_combination hD + h

private theorem laguerre_ode (d n : ℕ) :
    X * (laguerre d n).derivative.derivative + (C ((d:ℚ)/2)-X) * (laguerre d n).derivative +
      C (n:ℚ) * laguerre d n = 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [laguerre_derivative_step d n ih, derivative_sub, Nat.cast_succ, laguerre_raise]
    simp only [map_add] at *
    linear_combination ih

/-- Standard three-term recurrence in the ordinary normalization. This division-free
identity lets rational certificate generators identify their coefficient arrays. -/
theorem laguerre_recurrence (d n : ℕ) :
    C ((n:ℚ)+2) * laguerre d (n+2) =
      (C (2*(n:ℚ)+(d:ℚ)/2+2)-X) * laguerre d (n+1) -
      C ((n:ℚ)+(d:ℚ)/2) * laguerre d n := by
  have hR := laguerre_raise d n
  have hN := laguerre_raise d (n+1)
  rw [laguerre_derivative_step d n (laguerre_ode d n)] at hN
  push_cast at hR hN ⊢
  simp only [map_add, map_mul, map_one, C_ofNat] at hN hR ⊢
  linear_combination hN - hR

end HighD
