import HighD.RouteCertificateRay

namespace HighD.RouteCertificate

/-- Product of integer polynomials in ascending coefficient order. -/
def product : List ℤ → List ℤ → List ℤ
  | [], _ => []
  | c :: cs, q => axpy c q (0 :: product cs q)

theorem value_product (p q : List ℤ) (x : ℝ) :
    value (product p q) x = value p x * value q x := by
  induction p with
  | nil => simp [product]
  | cons c cs ih => simp [product, value_axpy, ih]; ring

/-- Coefficients of h H² + k (DX-A) K² + r R. -/
def sos (h k r A D : ℤ) (H K R : List ℤ) : List ℤ :=
  axpy h (product H H) (axpy k (affine (-A) D 0 (product K K)) (axpy r R []))

theorem sos_nonnegative {p H K R : List ℤ} {s h k r A D : ℤ}
    (hs : 0 < s) (hh : 0 ≤ h) (hk : 0 ≤ k) (hr : 0 ≤ r)
    (hD : 0 < D) (hA : 0 ≤ A) (hR : nonneg R = true)
    (hid : axpy s p [] = sos h k r A D H K R)
    {x : ℝ} (hx : (A : ℝ) / D ≤ x) : 0 ≤ value p x := by
  have hd : 0 < (D : ℝ) := by exact_mod_cast hD
  have hx0 : 0 ≤ x := (div_nonneg (by exact_mod_cast hA) hd.le).trans hx
  have hz : 0 ≤ -(A : ℝ) + (D : ℝ)*x := by
    have := (div_le_iff₀ hd).mp hx
    nlinarith only [this]
  have hid' := congrArg (fun v => value v x) hid
  simp only [sos, value_axpy, value_nil, add_zero, value_product, value_affine,
    Int.cast_zero, Int.cast_neg, zero_add] at hid'
  suffices hp : 0 ≤ (s : ℝ) * value p x from nonneg_of_mul_nonneg_right hp (by exact_mod_cast hs)
  rw [hid']
  exact add_nonneg (mul_nonneg (by exact_mod_cast hh) (mul_self_nonneg _))
    (add_nonneg (mul_nonneg (by exact_mod_cast hk) (mul_nonneg hz (mul_self_nonneg _)))
      (mul_nonneg (by exact_mod_cast hr) (nonneg_sound R hx0 hR)))

end HighD.RouteCertificate
