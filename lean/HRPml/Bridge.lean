import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Algebra.Polynomial.Monic
import HRPml.Basic
/-!
# Bridge from the list model to Mathlib's `Polynomial ℤ`
-/
open Polynomial

namespace HRP

/-- HRP in Mathlib's language. -/
def MHasHRP (q : ℕ) (f : ℤ[X]) : Prop :=
  ∃ g : ℤ[X], (g * f).Monic ∧ 1 ≤ (g * f).natDegree ∧
    ((g * f).coeff 0 = q ∨ (g * f).coeff 0 = -q) ∧
    ∀ i, 0 < i → i < (g * f).natDegree → |(g * f).coeff i| ≤ (q : ℤ) - 1

/-- Lists (lowest degree first) as polynomials. -/
noncomputable def toPoly : List Int → ℤ[X]
  | [] => 0
  | a :: p => C a + X * toPoly p

theorem toPoly_padd : ∀ p q, toPoly (padd p q) = toPoly p + toPoly q
  | [], q => by simp [padd, toPoly]
  | a :: p, [] => by simp [padd, toPoly]
  | a :: p, b :: q => by
      simp only [padd, toPoly, toPoly_padd p q, C_add]; ring

theorem toPoly_map_mul (a : Int) : ∀ q, toPoly (q.map (a * ·)) = C a * toPoly q
  | [] => by simp [toPoly]
  | b :: q => by simp only [List.map, toPoly, toPoly_map_mul a q, C_mul]; ring

theorem toPoly_pmul : ∀ p q, toPoly (pmul p q) = toPoly p * toPoly q
  | [], q => by simp [pmul, toPoly]
  | a :: p, q => by
      simp only [pmul, toPoly_padd, toPoly_map_mul, toPoly, toPoly_pmul p q, C_0]; ring

theorem coeff_toPoly : ∀ (l : List Int) (i : ℕ), (toPoly l).coeff i = l.getD i 0
  | [], i => by simp [toPoly]
  | a :: p, 0 => by simp [toPoly]
  | a :: p, i + 1 => by
      rw [toPoly, coeff_add, coeff_C_succ, coeff_X_mul, coeff_toPoly p i]; simp

end HRP

namespace HRP
open Polynomial

theorem natDegree_toPoly_le (l : List Int) : (toPoly l).natDegree ≤ l.length - 1 := by
  apply natDegree_le_iff_coeff_eq_zero.mpr
  intro n hn
  rw [coeff_toPoly]
  have : l.length ≤ n := by omega
  simp [List.getD_eq_getElem?_getD, List.getElem?_eq_none this]

theorem getLast_getD {l : List Int} {a : Int} (h : l.getLast? = some a) :
    l.getD (l.length - 1) 0 = a := by
  rw [List.getLast?_eq_getElem?] at h
  simp [List.getD_eq_getElem?_getD, h]

theorem natDegree_toPoly {l : List Int} (h : l.getLast? = some 1) :
    (toPoly l).natDegree = l.length - 1 := by
  apply le_antisymm (natDegree_toPoly_le l)
  apply le_natDegree_of_ne_zero
  rw [coeff_toPoly, getLast_getD h]; decide

theorem monic_toPoly {l : List Int} (h : l.getLast? = some 1) : (toPoly l).Monic := by
  unfold Monic leadingCoeff
  rw [natDegree_toPoly h, coeff_toPoly, getLast_getD h]

theorem middle_mem {h : List Int} {i : ℕ} (hi0 : 0 < i) (hi : i < h.length - 1) :
    h.getD i 0 ∈ middle h := by
  unfold middle
  have hlen : i - 1 < ((h.drop 1).dropLast).length := by simp; omega
  have : ((h.drop 1).dropLast)[i - 1] = h.getD i 0 := by
    simp [List.getElem_dropLast, List.getD_eq_getElem?_getD]
    rw [List.getElem?_eq_getElem (by omega)]
    simp; congr 1; omega
  rw [← this]; exact List.getElem_mem hlen

/-- Every certificate checked in the list model gives HRP for the Mathlib polynomial. -/
theorem HRPForm.toM {q : ℕ} {h : List Int} (hq : 1 ≤ q) (H : HRPForm q h) :
    (toPoly h).Monic ∧ 1 ≤ (toPoly h).natDegree ∧
    ((toPoly h).coeff 0 = q ∨ (toPoly h).coeff 0 = -q) ∧
    ∀ i, 0 < i → i < (toPoly h).natDegree → |(toPoly h).coeff i| ≤ (q : ℤ) - 1 := by
  obtain ⟨hlen, hc, hm, hs⟩ := H
  have hd := natDegree_toPoly hm
  refine ⟨monic_toPoly hm, by omega, ?_, ?_⟩
  · rw [coeff_toPoly]
    cases h with
    | nil => simp at hlen
    | cons a t => simp at hc ⊢; exact hc
  · intro i hi0 hi
    rw [hd] at hi
    rw [coeff_toPoly]
    have := hs _ (middle_mem hi0 hi)
    rw [Int.abs_eq_natAbs]; omega

theorem HasHRP.toM {q : ℕ} {f : List Int} (hq : 1 ≤ q) (H : HasHRP q f) : MHasHRP q (toPoly f) := by
  obtain ⟨g, hg⟩ := H
  refine ⟨toPoly g, ?_⟩
  rw [← toPoly_pmul]
  exact hg.toM hq

end HRP
