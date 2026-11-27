import Mathlib.Analysis.Fourier.FourierTransform
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

/-! The plus sign uncertainty constant, with the Lebesgue Fourier transform on
Euclidean space and the geometric mean of the two last sign-change radii. -/

namespace HighD

open MeasureTheory Set
open scoped FourierTransform

abbrev Space (d : ℕ) := EuclideanSpace ℝ (Fin d)

def goodRadii {d : ℕ} (f : Space d → ℂ) : Set ℝ :=
  {r | 0 ≤ r ∧ ∀ x, r ≤ ‖x‖ → 0 ≤ (f x).re}

noncomputable def lastRadius {d : ℕ} (f : Space d → ℂ) : ℝ := sInf (goodRadii f)

/-- Continuous representatives of the real even Fourier pairs in the plus class. -/
structure Admissible {d : ℕ} (f : Space d → ℂ) : Prop where
  continuous_f : Continuous f
  integrable_f : Integrable f
  integrable_ft : Integrable (𝓕 f)
  nonzero : f ≠ 0
  even_f : ∀ x, f (-x) = f x
  real_f : ∀ x, (f x).im = 0
  real_ft : ∀ x, (𝓕 f x).im = 0
  origin_f : (f 0).re ≤ 0
  origin_ft : (𝓕 f 0).re ≤ 0
  eventual_f : (goodRadii f).Nonempty
  eventual_ft : (goodRadii (𝓕 f)).Nonempty

def radiusMeans (d : ℕ) : Set ℝ :=
  {v | ∃ f : Space d → ℂ, Admissible f ∧ v = Real.sqrt (lastRadius f * lastRadius (𝓕 f))}

noncomputable def Aplus (d : ℕ) : ℝ := sInf (radiusMeans d)

theorem Aplus_sq_le_of_selfDual {d : ℕ} {f : Space d → ℂ}
    (hc : Continuous f) (hi : Integrable f) (hn : f ≠ 0)
    (he : ∀ x, f (-x) = f x) (hre : ∀ x, (f x).im = 0)
    (h0 : (f 0).re ≤ 0) (hF : 𝓕 f = f) {r : ℝ} (hr : r ∈ goodRadii f) :
    Aplus d ^ 2 ≤ r ^ 2 := by
  have ha : Admissible f :=
    ⟨hc, hi, by rwa [hF], hn, he, hre, by rwa [hF], h0, by rwa [hF],
      ⟨r, hr⟩, by rw [hF]; exact ⟨r, hr⟩⟩
  have hR : 0 ≤ lastRadius f := le_csInf ⟨r, hr⟩ (fun _ hv => hv.1)
  have hle : lastRadius f ≤ r := csInf_le ⟨0, fun _ hv => hv.1⟩ hr
  have hm : lastRadius f ∈ radiusMeans d :=
    ⟨f, ha, by rw [hF, Real.sqrt_mul_self hR]⟩
  have hb (v : ℝ) (hv : v ∈ radiusMeans d) : 0 ≤ v := by
    obtain ⟨g, _, rfl⟩ := hv
    exact Real.sqrt_nonneg _
  have hal : 0 ≤ Aplus d := le_csInf ⟨_, hm⟩ hb
  have hau : Aplus d ≤ r := (csInf_le ⟨0, hb⟩ hm).trans hle
  exact pow_le_pow_left₀ hal hau 2

theorem radial_cutoff {d : ℕ} {t : ℝ} (ht : 0 ≤ t) (x : Space d)
    (hx : Real.sqrt (t / (2 * Real.pi)) ≤ ‖x‖) : t ≤ 2 * Real.pi * ‖x‖ ^ 2 := by
  have hπ : 0 < 2 * Real.pi := by positivity
  have hs := Real.sq_sqrt (div_nonneg ht hπ.le)
  have h := pow_le_pow_left₀ (Real.sqrt_nonneg _) hx 2
  rw [hs, div_le_iff₀ hπ] at h
  simpa [mul_comm] using h

end HighD
