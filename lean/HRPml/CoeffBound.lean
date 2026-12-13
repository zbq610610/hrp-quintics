import Mathlib.Analysis.Polynomial.MahlerMeasure
/-!
# Coefficient bound for expanding polynomials

If `f ∈ ℤ[X]` is monic and every complex root has modulus `> 1`, then
`|coeff f n| ≤ (deg f choose n) * |f(0)|`.
This is the bound that makes the enumeration of expanding polynomials with fixed `q = |f(0)|` finite.
-/
open Polynomial

namespace HRP

/-- `f` is expanding: all complex roots lie outside the closed unit disc. -/
def Expanding (f : ℤ[X]) : Prop :=
  ∀ z ∈ (f.map (Int.castRingHom ℂ)).roots, 1 < ‖z‖

theorem mahlerMeasure_eq_of_expanding {f : ℤ[X]} (hm : f.Monic) (he : Expanding f) :
    (f.map (Int.castRingHom ℂ)).mahlerMeasure = |(f.coeff 0 : ℝ)| := by
  set P := f.map (Int.castRingHom ℂ) with hP
  have hPm : P.Monic := hm.map _
  have hspl : Splits P := IsAlgClosed.splits P
  rw [mahlerMeasure_eq_leadingCoeff_mul_prod_roots, hPm.leadingCoeff, norm_one, one_mul]
  have h1 : P.roots.map (fun a ↦ max 1 ‖a‖) = P.roots.map (fun a ↦ ‖a‖) := by
    apply Multiset.map_congr rfl
    intro z hz
    exact max_eq_right (le_of_lt (he z hz))
  rw [h1]
  have h0 : P.coeff 0 = (-1) ^ P.natDegree * P.roots.prod :=
    hspl.coeff_zero_eq_prod_roots_of_monic hPm
  have hc : P.coeff 0 = (f.coeff 0 : ℂ) := by simp [hP, coeff_map]
  have : ‖P.coeff 0‖ = (P.roots.map (fun a ↦ ‖a‖)).prod := by
    rw [h0, norm_mul, norm_pow, norm_neg, norm_one, one_pow, one_mul]
    exact (Multiset.prod_hom P.roots (normHom : ℂ →*₀ ℝ)).symm
  rw [← this, hc]
  simp [Complex.norm_intCast]

theorem coeff_bound_of_expanding {f : ℤ[X]} (hm : f.Monic) (he : Expanding f) (n : ℕ) :
    |(f.coeff n : ℝ)| ≤ (f.natDegree.choose n) * |(f.coeff 0 : ℝ)| := by
  have h := norm_coeff_le_choose_mul_mahlerMeasure n (f.map (Int.castRingHom ℂ))
  rw [mahlerMeasure_eq_of_expanding hm he, natDegree_map_eq_of_injective
    (RingHom.injective_int (Int.castRingHom ℂ))] at h
  simpa [coeff_map, Complex.norm_intCast] using h

/-- Integer version. -/
theorem coeff_bound_of_expanding_int {f : ℤ[X]} (hm : f.Monic) (he : Expanding f) (n : ℕ) :
    |f.coeff n| ≤ (f.natDegree.choose n) * |f.coeff 0| := by
  have h := coeff_bound_of_expanding hm he n
  exact_mod_cast h

end HRP
