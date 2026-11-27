import HighD.FourierBasic

namespace HighD.FourierAux
open MeasureTheory Polynomial Set Filter
open scoped FourierTransform Topology RealInnerProductSpace

noncomputable def exponent (d n : ℕ) : ℝ := -(d/2 + (n : ℝ))
noncomputable def rate (a : ℝ) := 1/a - 1/2

/-- Gaussian generating kernel and its normalized parameter derivatives.
At a=1 this is the real radial Laguerre function of degree n. -/
noncomputable def family (d n : ℕ) (a : ℝ) (x : FourierSpace d) : ℝ :=
  a ^ exponent d n * ((laguerre d n).map (algebraMap ℚ ℝ)).eval (u x / a) *
    Real.exp (-rate a * u x)

theorem continuous_family (d n : ℕ) (a : ℝ) : Continuous (family d n a) := by
  unfold family u
  fun_prop

theorem deriv_family (d n : ℕ) (x : FourierSpace d) {a : ℝ} (ha : 0 < a) :
    HasDerivAt (fun t => family d n t x) (-((n : ℝ)+1) * family d (n+1) a x) a := by
  let p := (laguerre d n).map (algebraMap ℚ ℝ)
  have hz := (hasDerivAt_const a (u x)).div (hasDerivAt_id a) ha.ne'
  have hp := (p.hasDerivAt (u x / a)).comp a hz
  have he := (((((hasDerivAt_const a (1:ℝ)).div (hasDerivAt_id a) ha.ne').sub_const
    (1/2:ℝ)).neg.mul_const (u x)).exp)
  have h := ((Real.hasDerivAt_rpow_const (p := exponent d n) (Or.inl ha.ne')).mul hp).mul he
  apply h.congr_deriv
  have hE : exponent d (n+1) = exponent d n - 1 := by unfold exponent; push_cast; ring
  have hpow := Real.rpow_sub_one ha.ne' (exponent d n)
  simp only [family, laguerre, Polynomial.map_mul, Polynomial.map_add, Polynomial.map_sub,
    map_X, map_C, eval_mul, eval_add, eval_sub, eval_C, eval_X, ← derivative_map,
    map_inv₀, map_add, map_div₀, map_natCast, map_one, map_ofNat, hE, hpow, rate, Function.comp_apply, id_eq, zero_mul,
    zero_sub, mul_one, Pi.neg_apply, Pi.div_apply, Pi.mul_apply, Polynomial.map_natCast, eval_natCast]
  dsimp [p]
  unfold exponent
  field_simp
  ring

theorem family_bound (d n : ℕ) {l h : ℝ} (hl : 0 < l) (hh : h < 2) (hlh : l < h) :
    ∃ B : FourierSpace d → ℝ, Integrable B ∧ ∀ x a, l < a → a < h → |family d n a x| ≤ B x := by
  have hpos : 0 < h := hl.trans hlh
  have hr : 0 < rate h := by unfold rate; rw [sub_pos]; exact (one_div_lt_one_div_of_lt hpos hh)
  obtain ⟨B,hB,hpoly⟩ := polynomial_bound (d := d) ((laguerre d n).map (algebraMap ℚ ℝ))
    (M := 1/l) (by positivity) hr
  refine ⟨_, hB.const_mul (l ^ exponent d n), ?_⟩
  intro x a hla hah
  have ha := hl.trans hla
  have hux := u_nonneg x
  have hR : rate h ≤ rate a := by
    unfold rate
    gcongr
  have hz : u x/a ≤ (1/l)*u x := by rw [one_div_mul_eq_div]; gcongr
  have hP := hpoly x (u x/a) (by positivity) hz
  have hA : a ^ exponent d n ≤ l ^ exponent d n :=
    Real.rpow_le_rpow_of_nonpos hl hla.le (by unfold exponent; exact neg_nonpos.mpr (by positivity))
  rw [family, abs_mul, abs_mul, abs_of_pos (Real.rpow_pos_of_pos ha _), Real.abs_exp, mul_assoc]
  apply le_trans _ (mul_le_mul_of_nonneg_left hP (Real.rpow_nonneg hl.le _))
  gcongr

noncomputable def mode (d n : ℕ) (a : ℝ) (x : FourierSpace d) : ℂ := family d n a x

theorem mode_deriv (d n : ℕ) (x : FourierSpace d) {a : ℝ} (ha : 0 < a) :
    HasDerivAt (fun t => mode d n t x) (-((n:ℂ)+1)*mode d (n+1) a x) a := by
  simpa [mode] using (deriv_family d n x ha).ofReal_comp

theorem fourier_deriv_mode (d n : ℕ) (w : FourierSpace d) {a : ℝ} (ha : 0 < a) (ha' : a < 2) :
    HasDerivAt (fun t => 𝓕 (mode d n t) w)
      (-((n:ℂ)+1) * 𝓕 (mode d (n+1) a) w) a := by
  let l := a/2
  let h := (a+2)/2
  have hl : 0 < l := by dsimp [l]; positivity
  have hla : l < a := by dsimp [l]; linarith
  have hah : a < h := by dsimp [h]; linarith
  have hh : h < 2 := by dsimp [h]; linarith
  obtain ⟨B,hB,h0⟩ := family_bound d n hl hh (hla.trans hah)
  obtain ⟨D,hD,h1⟩ := family_bound d (n+1) hl hh (hla.trans hah)
  let K (x : FourierSpace d) : ℂ := Complex.exp ((↑(-2 * Real.pi * ⟪x,w⟫) : ℂ) * Complex.I)
  have kN (x) : ‖K x‖ = 1 := Complex.norm_exp_ofReal_mul_I _
  have kC : Continuous K := by unfold K; fun_prop
  let F (t : ℝ) (x : FourierSpace d) := K x * mode d n t x
  let F' (t : ℝ) (x : FourierSpace d) := K x * (-((n:ℂ)+1) * mode d (n+1) t x)
  have hcont (t : ℝ) (m : ℕ) : Continuous (mode d m t) :=
    Complex.continuous_ofReal.comp (continuous_family d m t)
  have hF : ∀ t, Continuous (F t) := fun t => kC.mul (hcont t n)
  have hF' : Continuous (F' a) := kC.mul (continuous_const.mul (hcont a (n+1)))
  have hI : Integrable (F a) := by
    apply hB.mono' (hF a).aestronglyMeasurable
    filter_upwards with x
    simpa [F, norm_mul, kN, mode, Real.norm_eq_abs] using h0 x a hla hah
  have hi := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (F := F) (F' := F') (Ioo_mem_nhds hla hah)
    (Filter.Eventually.of_forall fun t => (hF t).aestronglyMeasurable)
    hI hF'.aestronglyMeasurable (bound := fun x => ‖-((n:ℂ)+1)‖ * D x)
    (ae_of_all _ fun x t ht => by
      simp only [F', norm_mul, kN, one_mul, mode, Complex.norm_real, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left (h1 x t ht.1 ht.2) (norm_nonneg _))
    (hD.const_mul _) (ae_of_all _ fun x t ht => (mode_deriv d n x (hl.trans ht.1)).const_mul (K x))
  convert hi.2 using 1
  · funext t
    rw [Real.fourier_eq']
    rfl
  · rw [Real.fourier_eq', ← integral_const_mul]
    apply integral_congr_ae
    filter_upwards with x
    change _ * (K x * _) = K x * (_ * _)
    ring

end HighD.FourierAux
