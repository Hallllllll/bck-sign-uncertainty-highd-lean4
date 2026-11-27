import HighD.Bound
import HighD.Positivity

/-! Division-free certificates. All executable coefficients are integers in
ascending order. The interpretation in ℚ[X] is used only by soundness proofs. -/
namespace HighD.RouteCertificate

open Polynomial
open scoped FourierTransform

noncomputable def polynomial : List ℤ → ℚ[X]
  | [] => 0
  | c :: cs => C (c : ℚ) + X * polynomial cs

/-- Add a multiple of one dense list into another, preserving its degree bound. -/
def axpy (a : ℤ) : List ℤ → List ℤ → List ℤ
  | [], q => q
  | c :: cs, [] => a*c :: axpy a cs []
  | c :: cs, e :: es => (a*c+e) :: axpy a cs es

theorem polynomial_axpy (a : ℤ) (p q : List ℤ) :
    polynomial (axpy a p q) = C (a : ℚ) * polynomial p + polynomial q := by
  induction p generalizing q with
  | nil => simp [polynomial, axpy]
  | cons c cs ih =>
    cases q <;> simp [polynomial, axpy, ih] <;> ring

/-- Carry form of c + (a+bX)P, including the final leading coefficient. -/
def affine (a b : ℤ) : ℤ → List ℤ → List ℤ
  | c, [] => [c]
  | c, e :: es => (c+a*e) :: affine a b (b*e) es

theorem polynomial_affine (a b c : ℤ) (p : List ℤ) :
    polynomial (affine a b c p) =
      C (c : ℚ) + (C (a : ℚ) + C (b : ℚ) * X) * polynomial p := by
  induction p generalizing c with
  | nil => simp [affine, polynomial]
  | cons e es ih => simp [affine, polynomial, ih]; ring

/-- Integer Laguerre raising operator. The coefficient multiplier increases by
two after every monomial because 2X P' acts diagonally with eigenvalues 2j. -/
def raiseAux : ℤ → ℤ → List ℤ → List ℤ
  | _, c, [] => [c]
  | k, c, e :: es => (c+k*e) :: raiseAux (k+2) (-2*e) es

theorem polynomial_raiseAux (k c : ℤ) (p : List ℤ) :
    polynomial (raiseAux k c p) = C (c : ℚ) +
      (C (k : ℚ) - 2*X) * polynomial p + 2*X*(polynomial p).derivative := by
  induction p generalizing k c with
  | nil => simp [raiseAux, polynomial]
  | cons e es ih => simp [raiseAux, polynomial, ih, derivative_mul, map_ofNat]; ring

def raiseMode (d n : ℕ) (p : List ℤ) := raiseAux (2*(n : ℤ)+d) 0 p

def modeScale (n : ℕ) : ℚ := 2^n * n.factorial

theorem raiseMode_sound (d n : ℕ) (p : List ℤ)
    (h : polynomial p = C (modeScale n) * laguerre d n) :
    polynomial (raiseMode d n p) = C (modeScale (n+1)) * laguerre d (n+1) := by
  rw [raiseMode, polynomial_raiseAux, h, laguerre]
  conv_rhs => rw [← mul_assoc, ← map_mul]
  have hs : modeScale (n+1) * ((n : ℚ)+1)⁻¹ = 2 * modeScale n := by
    rw [modeScale, modeScale, Nat.factorial_succ, pow_succ, Nat.cast_mul, Nat.cast_succ]
    field_simp
  rw [hs]
  have hd : (2 : ℚ[X]) * C ((d : ℚ)/2) = C (d : ℚ) := by
    rw [← map_ofNat C 2, ← map_mul]
    congr 1
    ring
  push_cast
  simp only [derivative_C_mul, map_add, map_mul, map_ofNat, map_zero, zero_add]
  linear_combination -(C (modeScale n) * laguerre d n) * hd

/-- Walk forward once through the even modes. Inputs weight the integral
basis B_n = 2^n n! L_n. -/
def expandFrom (d k : ℕ) (p : List ℤ) : List ℤ → List ℤ
  | [] => []
  | w :: ws => axpy w p (expandFrom d (k+1)
      (raiseMode d (2*k+1) (raiseMode d (2*k) p)) ws)

def expand (d : ℕ) (ws : List ℤ) := expandFrom d 0 [1] ws

theorem expandFrom_sound (d k : ℕ) (p ws : List ℤ)
    (hp : polynomial p = C (modeScale (2*k)) * laguerre d (2*k)) :
    polynomial (expandFrom d k p ws) =
      ∑ i ∈ Finset.range ws.length,
        C (((ws[i]?.getD 0 : ℤ) : ℚ) * modeScale (2*(k+i))) * laguerre d (2*(k+i)) := by
  induction ws generalizing k p with
  | nil => simp [expandFrom, polynomial]
  | cons w ws ih =>
    have hnext := raiseMode_sound d (2*k+1) _ (raiseMode_sound d (2*k) p hp)
    rw [show 2*k+1+1 = 2*(k+1) by omega] at hnext
    rw [expandFrom, polynomial_axpy, hp, ih _ _ hnext, List.length_cons, Finset.sum_range_succ']
    simp only [List.getElem?_cons_zero, Option.getD_some, Nat.add_zero, List.getElem?_cons_succ,
      map_mul, Nat.succ_add, Nat.add_succ]
    ring

theorem expand_sound (d : ℕ) (ws : List ℤ) :
    polynomial (expand d ws) = ∑ i ∈ Finset.range ws.length,
      C (((ws[i]?.getD 0 : ℤ) : ℚ) * modeScale (2*i)) * laguerre d (2*i) := by
  simpa [expand] using expandFrom_sound d 0 [1] ws (by simp [polynomial, modeScale])

end HighD.RouteCertificate
