import Mathlib.Algebra.Algebra.Rat
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring

/-! Exact rational certificates for a polynomial on a closed ray.
Coefficients are in ascending monomial order. Zeros, including trailing
zeros, are allowed. All computational definitions use rational arithmetic. -/

namespace HighD.Positivity

open Polynomial

/-- Horner reconstruction of the rational polynomial. -/
noncomputable def poly : List ℚ → ℚ[X]
  | [] => 0
  | c :: cs => C c + X * poly cs

/-- Horner evaluation after embedding rational coefficients in the reals. -/
noncomputable def value : List ℚ → ℝ → ℝ
  | [], _ => 0
  | c :: cs, x => c + x * value cs x

theorem eval_poly (cs : List ℚ) (x : ℝ) :
    (poly cs).eval₂ (algebraMap ℚ ℝ) x = value cs x := by
  induction cs with
  | nil => simp [poly, value]
  | cons c cs ih => simp [poly, value, ih]

/-- Coefficients of c + (a + Y) * q(Y). The recursive carry supplies
the coefficient from the product Y * q(Y). -/
def shiftStep (a c : ℚ) : List ℚ → List ℚ
  | [] => [c]
  | b :: bs => (c + a * b) :: shiftStep a b bs

private theorem value_shiftStep (a c : ℚ) (cs : List ℚ) (y : ℝ) :
    value (shiftStep a c cs) y = c + ((a : ℝ) + y) * value cs y := by
  induction cs generalizing c with
  | nil => simp [shiftStep, value]
  | cons b bs ih =>
    simp only [shiftStep, value, Rat.cast_add, Rat.cast_mul, ih]
    ring

/-- Ascending coefficients of P(a + Y). -/
def shift (a : ℚ) : List ℚ → List ℚ
  | [] => []
  | c :: cs => shiftStep a c (shift a cs)

theorem value_shift (a : ℚ) (cs : List ℚ) (y : ℝ) :
    value (shift a cs) y = value cs (a + y) := by
  induction cs with
  | nil => rfl
  | cons c cs ih => simp only [shift, value_shiftStep, value, ih]

/-- Lower bound for q(y) on 0 ≤ y ≤ w. A negative tail bound takes
its worst value at w after multiplication by y. -/
def lower (w : ℚ) : List ℚ → ℚ
  | [] => 0
  | c :: cs => c + min 0 (lower w cs) * w

theorem lower_le (w : ℚ) (cs : List ℚ) {y : ℝ} (hy : 0 ≤ y) (hw : y ≤ w) :
    (lower w cs : ℝ) ≤ value cs y := by
  induction cs with
  | nil => simp [lower, value]
  | cons c cs ih =>
    simp only [lower, value, Rat.cast_add, Rat.cast_mul, add_le_add_iff_left]
    have h₀ : ((min 0 (lower w cs) : ℚ) : ℝ) ≤ 0 := by exact_mod_cast min_le_left _ _
    have h₁ : ((min 0 (lower w cs) : ℚ) : ℝ) ≤ (lower w cs : ℝ) := by
      exact_mod_cast min_le_right _ _
    calc
      _ ≤ ((min 0 (lower w cs) : ℚ) : ℝ) * y := mul_le_mul_of_nonpos_left hw h₀
      _ ≤ value cs y * y := mul_le_mul_of_nonneg_right (h₁.trans ih) hy
      _ = _ := mul_comm _ _

private theorem value_nonneg (cs : List ℚ) {y : ℝ} (hy : 0 ≤ y)
    (h : cs.all (fun c => decide (0 ≤ c)) = true) : 0 ≤ value cs y := by
  induction cs with
  | nil => exact le_refl _
  | cons c cs ih =>
    simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    exact add_nonneg (by exact_mod_cast h.1) (mul_nonneg hy (ih h.2))

/-- Each cut closes one bounded interval. After the last cut, the shifted
coefficients must all be nonnegative. An empty cut list certifies a single ray. -/
def rayCheck (cs : List ℚ) (a : ℚ) : List ℚ → Bool
  | [] => (shift a cs).all (fun c => decide (0 ≤ c))
  | b :: bs => decide (a < b) && decide (0 ≤ lower (b - a) (shift a cs)) &&
      rayCheck cs b bs

theorem rayCheck_sound {cs : List ℚ} {a : ℚ} {cuts : List ℚ}
    (h : rayCheck cs a cuts = true) {x : ℝ} (hx : (a : ℝ) ≤ x) :
    0 ≤ (poly cs).eval₂ (algebraMap ℚ ℝ) x := by
  rw [eval_poly]
  induction cuts generalizing a with
  | nil =>
    have hv := value_nonneg (shift a cs) (sub_nonneg.mpr hx) h
    simpa only [value_shift, add_sub_cancel] using hv
  | cons b bs ih =>
    simp only [rayCheck, Bool.and_eq_true, decide_eq_true_eq] at h
    by_cases hb : (b : ℝ) ≤ x
    · exact ih h.2 hb
    · have hw : x - (a : ℝ) ≤ ((b - a : ℚ) : ℝ) := by
        rw [Rat.cast_sub]
        exact sub_le_sub_right (le_of_not_ge hb) _
      have hv := lower_le (b - a) (shift a cs) (sub_nonneg.mpr hx) hw
      rw [value_shift, add_sub_cancel] at hv
      exact (show (0 : ℝ) ≤ (lower (b - a) (shift a cs) : ℝ) by exact_mod_cast h.1.2).trans hv

/-- At the origin only the constant coefficient contributes. -/
def originCheck (cs : List ℚ) : Bool := decide (cs.headD 0 < 0)

theorem originCheck_sound {cs : List ℚ} (h : originCheck cs = true) :
    (poly cs).eval₂ (algebraMap ℚ ℝ) 0 < 0 := by
  have hc : cs.headD 0 < 0 := of_decide_eq_true h
  cases cs with
  | nil => simp at hc
  | cons c cs =>
    rw [eval_poly]
    simpa [value] using (show (c : ℝ) < 0 by exact_mod_cast hc)

end HighD.Positivity
