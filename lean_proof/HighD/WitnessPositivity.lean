import HighD.Positivity
import HighD.Data

namespace HighD.WitnessPositivity
open HighD.Positivity

set_option maxRecDepth 8192 in
set_option maxHeartbeats 8000000 in
theorem ray_certificate : rayCheck _root_.HighD.Data.powers _root_.HighD.Data.cutoff _root_.HighD.Data.cuts = true := by
  decide +kernel

theorem ray_nonneg {x : ℝ} (hx : (_root_.HighD.Data.cutoff : ℝ) ≤ x) :
    0 ≤ (poly _root_.HighD.Data.powers).eval₂ (algebraMap ℚ ℝ) x :=
  rayCheck_sound ray_certificate hx

theorem origin_certificate : originCheck _root_.HighD.Data.powers = true := by
  decide +kernel

theorem origin_neg : (poly _root_.HighD.Data.powers).eval₂ (algebraMap ℚ ℝ) 0 < 0 :=
  originCheck_sound origin_certificate

end HighD.WitnessPositivity
