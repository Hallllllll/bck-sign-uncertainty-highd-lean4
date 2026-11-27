import HighD.FourierBasic
import HighD.Positivity

/-! An executable map from even Laguerre coordinates to rational power coefficients. -/

namespace HighD.Coefficients

open Polynomial HighD.Positivity

def add : List ℚ → List ℚ → List ℚ
  | [], bs => bs
  | a :: as, [] => a :: as
  | a :: as, b :: bs => (a+b) :: add as bs

def scale (r : ℚ) (cs : List ℚ) := cs.map (r * ·)

theorem poly_add (as bs : List ℚ) : poly (add as bs) = poly as + poly bs := by
  induction as generalizing bs with
  | nil => simp [add, poly]
  | cons a as ih =>
    cases bs with
    | nil => simp [add, poly]
    | cons b bs => simp only [add, poly, ih, map_add]; ring

theorem poly_scale (r : ℚ) (as : List ℚ) : poly (scale r as) = C r * poly as := by
  induction as with
  | nil => simp [poly, scale]
  | cons a as ih =>
    change C (r*a) + X * poly (scale r as) = C r * (C a + X * poly as)
    rw [ih, map_mul]
    ring

/-- Coefficients of k*p + X*p', applied from the constant term upwards. -/
def euler (k : ℚ) : List ℚ → List ℚ
  | [] => []
  | c :: cs => (k*c) :: euler (k+1) cs

theorem poly_euler (k : ℚ) (cs : List ℚ) :
    poly (euler k cs) = C k * poly cs + X * (poly cs).derivative := by
  induction cs generalizing k with
  | nil => simp [poly, euler]
  | cons c cs ih =>
    simp only [euler, poly, ih, map_mul, map_add, map_one,
      derivative_mul, derivative_C, derivative_X]
    ring

def mode (d : ℕ) : ℕ → List ℚ
  | 0 => [1]
  | n+1 =>
    let p := mode d n
    scale ((n:ℚ)+1)⁻¹ (add (euler ((n:ℚ)+d/2) p) (0 :: scale (-1) p))

theorem poly_mode (d n : ℕ) : poly (mode d n) = laguerre d n := by
  induction n with
  | zero => simp [mode, poly, laguerre]
  | succ n ih =>
    simp only [mode, poly_scale, poly_add, poly_euler, poly, map_zero, map_neg, map_one, ih,
      laguerre]
    ring

def expansion (d : ℕ) (a : ℕ → ℚ) : ℕ → List ℚ
  | 0 => []
  | m+1 => add (expansion d a m) (scale (a m) (mode d (2*m)))

theorem poly_expansion (d : ℕ) (a : ℕ → ℚ) (count : ℕ) :
    poly (expansion d a count) =
      ∑ m ∈ Finset.range count, C (a m) * laguerre d (2*m) := by
  induction count with
  | zero => simp [expansion, poly]
  | succ m ih => rw [expansion, poly_add, poly_scale, poly_mode, ih, Finset.sum_range_succ]

end HighD.Coefficients
