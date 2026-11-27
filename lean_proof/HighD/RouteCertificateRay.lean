import HighD.RouteCertificate

namespace HighD.RouteCertificate

open Polynomial
open scoped FourierTransform

noncomputable def value (p : List ℤ) (x : ℝ) : ℝ :=
  (polynomial p).eval₂ (algebraMap ℚ ℝ) x

@[simp] theorem value_nil (x : ℝ) : value [] x = 0 := by simp [value, polynomial]

@[simp] theorem value_cons (c : ℤ) (p : List ℤ) (x : ℝ) :
    value (c :: p) x = (c : ℝ) + x * value p x := by
  simp only [value, polynomial, eval₂_C, eval₂_X, eval₂_mul, eval₂_add]; norm_num

theorem value_affine (a b c : ℤ) (p : List ℤ) (x : ℝ) :
    value (affine a b c p) x = c + ((a : ℝ) + b*x) * value p x := by
  simp only [value, polynomial_affine, eval₂_C, eval₂_X, eval₂_mul, eval₂_add]; norm_num

theorem value_axpy (a : ℤ) (p q : List ℤ) (x : ℝ) :
    value (axpy a p q) x = a * value p x + value q x := by
  simp only [value, polynomial_axpy, eval₂_C, eval₂_mul, eval₂_add]; norm_num

/-- Coefficients of D^length P((A+Y)/D), valid even for padded lists. -/
def homShift (A D : ℤ) : List ℤ → List ℤ
  | [] => []
  | c :: cs => affine A 1 (D^(cs.length+1)*c) (homShift A D cs)

theorem homShift_sound (A D : ℤ) (p : List ℤ) (x : ℝ) :
    value (homShift A D p) (D*x-A) = (D : ℝ)^p.length * value p x := by
  induction p with
  | nil => simp [homShift]
  | cons c cs ih =>
    rw [homShift, value_affine, ih, List.length_cons, value_cons]
    push_cast
    ring

def lower (w : ℤ) : List ℤ → ℤ
  | [] => 0
  | c :: cs => c + w * min 0 (lower w cs)

theorem lower_sound (w : ℤ) (p : List ℤ) {y : ℝ} (hy : 0 ≤ y) (hw : y ≤ w) :
    (lower w p : ℝ) ≤ value p y := by
  induction p with
  | nil => simp [lower]
  | cons c cs ih =>
    simp only [lower, Int.cast_add, Int.cast_mul, value_cons, add_le_add_iff_left]
    have h₀ : ((min 0 (lower w cs) : ℤ) : ℝ) ≤ 0 := by exact_mod_cast min_le_left _ _
    have h₁ : ((min 0 (lower w cs) : ℤ) : ℝ) ≤ (lower w cs : ℝ) := by
      exact_mod_cast min_le_right _ _
    exact (mul_le_mul_of_nonpos_right hw h₀).trans (mul_le_mul_of_nonneg_left (h₁.trans ih) hy)

def nonneg (p : List ℤ) := p.all (fun c => decide (0 ≤ c))

theorem nonneg_sound (p : List ℤ) {y : ℝ} (hy : 0 ≤ y) (h : nonneg p = true) :
    0 ≤ value p y := by
  induction p with
  | nil => simp
  | cons c cs ih =>
    change (decide (0 ≤ c) && nonneg cs) = true at h
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact value_cons c cs y ▸ add_nonneg (by exact_mod_cast h.1) (mul_nonneg hy (ih h.2))

/-- Cut endpoints are numerators over the common positive denominator D. -/
def ray (p : List ℤ) (D A : ℤ) : List ℤ → Bool
  | [] => nonneg (homShift A D p)
  | B :: bs => decide (A < B) && decide (0 ≤ lower (B-A) (homShift A D p)) && ray p D B bs

theorem ray_sound (p : List ℤ) {D A : ℤ} (hD : 0 < D) (cuts : List ℤ)
    (h : ray p D A cuts = true) {x : ℝ} (hx : (A : ℝ) ≤ D*x) : 0 ≤ value p x := by
  have hd : 0 < (D : ℝ)^p.length := pow_pos (by exact_mod_cast hD) _
  induction cuts generalizing A with
  | nil =>
    have hv := nonneg_sound _ (sub_nonneg.mpr hx) h
    rw [homShift_sound] at hv
    exact nonneg_of_mul_nonneg_right hv hd
  | cons b bs ih =>
    simp only [ray, Bool.and_eq_true, decide_eq_true_eq] at h
    by_cases hb : (b : ℝ) ≤ D*x
    · exact ih h.2 hb
    · have hw : D*x-(A : ℝ) ≤ ((b-A : ℤ) : ℝ) := by push_cast; linarith
      have hv := lower_sound _ (homShift A D p) (sub_nonneg.mpr hx) hw
      rw [homShift_sound] at hv
      exact nonneg_of_mul_nonneg_right ((show (0 : ℝ) ≤ (lower (b-A) (homShift A D p) : ℝ)
        by exact_mod_cast h.1.2).trans hv) hd

/-- Each pair (a,b) supplies the square (bX-a)^2. -/
def squares (p : List ℤ) : List (ℤ × ℤ) → List ℤ
  | [] => p
  | (a,b) :: fs => affine (-a) b 0 (affine (-a) b 0 (squares p fs))

/-- The exact rational-polynomial factorization underlying the sign transfer. -/
theorem polynomial_squares (p : List ℤ) (fs : List (ℤ × ℤ)) :
    polynomial (squares p fs) =
      (fs.map fun f => (C (f.2 : ℚ) * X - C (f.1 : ℚ))^2).prod * polynomial p := by
  induction fs with
  | nil => simp [squares]
  | cons f fs ih =>
    rcases f with ⟨a,b⟩
    simp only [squares, polynomial_affine, Int.cast_zero, map_zero, zero_add, Int.cast_neg,
      map_neg, List.map_cons, List.prod_cons, ih]
    ring

theorem coordinate_factorization {d : ℕ} {ws p q : List ℤ} {fs : List (ℤ × ℤ)} {s t : ℤ}
    (he : expand d ws = p) (hf : axpy s p [] = axpy t (squares q fs) []) :
    C (s : ℚ) * (∑ i ∈ Finset.range ws.length,
      C (((ws[i]?.getD 0 : ℤ) : ℚ) * modeScale (2*i)) * laguerre d (2*i)) =
      C (t : ℚ) * ((fs.map fun f => (C (f.2 : ℚ) * X - C (f.1 : ℚ))^2).prod * polynomial q) := by
  have h := congrArg polynomial hf
  simpa only [polynomial_axpy, polynomial, add_zero, ← he, expand_sound, polynomial_squares] using h

theorem squares_sound (p : List ℤ) (fs : List (ℤ × ℤ)) (x : ℝ) (h : 0 ≤ value p x) :
    0 ≤ value (squares p fs) x := by
  induction fs with
  | nil => exact h
  | cons f fs ih =>
    rcases f with ⟨a,b⟩
    simp only [squares, value_affine, Int.cast_zero, zero_add, ← mul_assoc, ← sq]
    exact mul_nonneg (sq_nonneg _) ih

theorem axpy_one_nil (p : List ℤ) : axpy 1 p [] = p := by
  induction p with
  | nil => rfl
  | cons c cs ih => simp [axpy, ih]

/-- Cross-multiplication permits independent primitive normalizations of
the Laguerre expansion and its square-free residual. -/
theorem factored_nonneg {p q : List ℤ} {fs : List (ℤ × ℤ)} {s t : ℤ}
    (hs : 0 < s) (ht : 0 ≤ t) (he : axpy s p [] = axpy t (squares q fs) [])
    {x : ℝ} (h : 0 ≤ value q x) : 0 ≤ value p x := by
  have hv := congrArg (fun z => value z x) he
  simp only [value_axpy, value_nil, add_zero] at hv
  exact nonneg_of_mul_nonneg_right (hv ▸ mul_nonneg (by exact_mod_cast ht) (squares_sound q fs x h))
    (by exact_mod_cast hs)

theorem selfDual {d : ℕ} {ws p : List ℤ} (he : expand d ws = p) :
    𝓕 (radialGaussian d (polynomial p)) = radialGaussian d (polynomial p) := by
  rw [← he, expand_sound]
  exact fourier_evenLaguerre_sum d _ _ id

theorem tail_of_certificate {p q : List ℤ} {fs : List (ℤ × ℤ)} {cuts : List ℤ}
    {D A s t : ℤ} (hD : 0 < D) (hs : 0 < s) (ht : 0 ≤ t)
    (hf : axpy s p [] = axpy t (squares q fs) []) (hr : ray q D A cuts = true)
    {x : ℝ} (hx : (A : ℝ)/D ≤ x) : 0 ≤ value p x := by
  apply factored_nonneg hs ht hf
  apply ray_sound q hD cuts hr
  simpa only [mul_comm x] using (div_le_iff₀ (show 0 < (D : ℝ) by exact_mod_cast hD)).mp hx

theorem bound {d : ℕ} {ws p q : List ℤ} {fs : List (ℤ × ℤ)} {cuts : List ℤ}
    {D A s t : ℤ} (hD : 0 < D) (hA : 0 ≤ A) (hs : 0 < s) (ht : 0 ≤ t)
    (he : expand d ws = p) (hf : axpy s p [] = axpy t (squares q fs) [])
    (ho : p.headD 0 < 0) (hr : ray q D A cuts = true) :
    Aplus d ^ 2 ≤ ((A : ℝ)/D) / (2*Real.pi) := by
  have hd : 0 < (D : ℝ) := by exact_mod_cast hD
  apply bound_of_radial (polynomial p) (div_nonneg (by exact_mod_cast hA) hd.le)
  · exact selfDual he
  · change value p 0 < 0
    cases p with
    | nil => simp at ho
    | cons c cs => simpa using ho
  · intro x hx
    exact tail_of_certificate hD hs ht hf hr hx

def intValue (p : List ℤ) (x : ℤ) := p.foldr (fun c v => c + x*v) 0

theorem intValue_sound (p : List ℤ) (x : ℤ) : (intValue p x : ℝ) = value p x := by
  induction p with
  | nil => simp [intValue]
  | cons c cs ih =>
    change ((c + x * intValue cs x : ℤ) : ℝ) = _
    rw [Int.cast_add, Int.cast_mul, ih, value_cons]

/-- A nonzero sample at a nonnegative integer witnesses nontriviality when
the origin is zero. Positive dimension makes that radial argument attainable. -/
theorem bound_nonpos {d : ℕ} {ws p q : List ℤ} {fs : List (ℤ × ℤ)} {cuts : List ℤ}
    {D A s t sample : ℤ} (hdim : 0 < d) (hD : 0 < D) (hA : 0 ≤ A)
    (hs : 0 < s) (ht : 0 ≤ t) (he : expand d ws = p)
    (hf : axpy s p [] = axpy t (squares q fs) []) (ho : p.headD 0 ≤ 0)
    (hu : 0 ≤ sample) (hv : intValue p sample ≠ 0) (hr : ray q D A cuts = true) :
    Aplus d ^ 2 ≤ ((A : ℝ)/D) / (2*Real.pi) := by
  let _ : Nonempty (Fin d) := ⟨⟨0, hdim⟩⟩
  have hπ : 0 < 2 * Real.pi := by positivity
  have hD' : 0 < (D : ℝ) := by exact_mod_cast hD
  have hA' : 0 ≤ (A : ℝ)/D := div_nonneg (by exact_mod_cast hA) hD'.le
  have hsamp : 0 ≤ (sample : ℝ)/(2*Real.pi) := div_nonneg (by exact_mod_cast hu) hπ.le
  obtain ⟨u, hur⟩ := exists_norm_eq (Space d) (Real.sqrt_nonneg ((sample : ℝ)/(2*Real.pi)))
  have harg : 2*Real.pi * ‖u‖^2 = sample := by
    rw [hur, Real.sq_sqrt hsamp]
    field_simp
  have hn : radialGaussian d (polynomial p) ≠ 0 := by
    intro hz
    have h := congrArg (fun f : Space d → ℂ => (f u).re) hz
    simp only [radialGaussian_apply, Complex.ofReal_re, harg, Pi.zero_apply, Complex.zero_re] at h
    have hzero : value p sample = 0 := (mul_eq_zero.mp h).resolve_right (Real.exp_pos _).ne'
    rw [← intValue_sound] at hzero
    exact hv (by exact_mod_cast hzero)
  have hg : (radialGaussian d (polynomial p) 0).re ≤ 0 := by
    rw [radialGaussian_apply, Complex.ofReal_re]
    simp only [norm_zero, zero_pow (by decide : 2 ≠ 0), mul_zero, Real.exp_zero, mul_one]
    change value p 0 ≤ 0
    cases p with
    | nil => simp
    | cons c cs => simpa using ho
  have hgood : Real.sqrt (((A : ℝ)/D)/(2*Real.pi)) ∈ goodRadii (radialGaussian d (polynomial p)) := by
    refine ⟨Real.sqrt_nonneg _, ?_⟩
    intro x hx
    rw [radialGaussian_apply, Complex.ofReal_re]
    exact mul_nonneg (tail_of_certificate hD hs ht hf hr (radial_cutoff hA' x hx)) (Real.exp_pos _).le
  exact (Aplus_sq_le_of_selfDual (continuous_radialGaussian d _) (integrable_radialGaussian d _) hn
    (fun x => by simp [radialGaussian_apply]) (fun _ => Complex.ofReal_im _) hg
    (selfDual he) hgood).trans_eq (Real.sq_sqrt (div_nonneg hA' hπ.le))

end HighD.RouteCertificate
