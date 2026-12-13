import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
/-!
# Algebraic identities used in the degree-five analysis
-/
namespace HRP

/-- The `Φ₆²` point: with `Φ₆ = z² - z + 1`, `R = (z+q)Φ₆ + u z² + v z`, `L = S - X z` and
`ε = z + z⁻¹ - 1` (so `Φ₆(z) = z ε`), we have `f(z) = Φ₆ R + z L = z² h`, where
`h = ε²(q+z) + ε(v+uz) + S z⁻¹ - X`. On `|z| = 1` this is `f(e^{iθ}) = e^{2iθ} h(θ)`. -/
theorem phi6_identity {K : Type*} [Field K] (z q u v S X : K) (hz : z ≠ 0) :
    let ε := z + z⁻¹ - 1
    (z^2 - z + 1) * ((z + q) * (z^2 - z + 1) + u * z^2 + v * z) + z * (S - X * z)
      = z^2 * (ε^2 * (q + z) + ε * (v + u * z) + S * z⁻¹ - X) := by
  intro ε
  simp only [ε]
  field_simp
  ring

/-- Integrality lemma K₂ (identity part): for `f = q (w x² + P x + τ) C(x)` with
`C = (x - 1 - a)(x² - 2ρc x + ρ²)`, `f(1) = -q a (w + P + τ)(1 - 2ρc + ρ²)`. -/
theorem K2_identity {K : Type*} [CommRing K] (q w P τ a ρ c : K) :
    let C := fun x : K => (x - 1 - a) * (x^2 - 2*ρ*c*x + ρ^2)
    q * (w * 1^2 + P * 1 + τ) * C 1 = -(q * a * (w + P + τ) * (1 - 2*ρ*c + ρ^2)) := by
  intro C; simp only [C]; ring

/-- The corner identity: if `f = (x - β) P` with `β = -q / p₀` then `f = x P + (q/p₀) P`. -/
theorem corner_identity {K : Type*} [Field K] (x q p0 Px : K) :
    (x - (-(q / p0))) * Px = x * Px + (q / p0) * Px := by ring

end HRP
