import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Algebra.Polynomial.Monic
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Tactic.LinearCombination
/-!
# The reduction lemma for the strata `f(1) = O(1)`

If `f = (X - 1) h + c` and `G = g' (1 + X + ⋯ + X^{n-1})`, then
`G f = Xⁿ (g' h) - g' h + c G`.
-/
open Polynomial Finset

namespace HRP

theorem reduction_identity (h g' : ℤ[X]) (c : ℤ) (n : ℕ) :
    (g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i) * ((X - 1) * h + C c)
      = X ^ n * (g' * h) - g' * h + C c * (g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i) := by
  have hg : (∑ i ∈ range n, (X : ℤ[X]) ^ i) * (X - 1) = X ^ n - 1 := geom_sum_mul X n
  linear_combination (g' * h) * hg

/-- Constant term: if `f(0) = s q` and `g'(0) = 1` then `(G f)(0) = s q` (for `n ≥ 1`). -/
theorem reduction_coeff_zero (h g' : ℤ[X]) (c : ℤ) (n : ℕ) (hn : 1 ≤ n)
    (hg0 : g'.coeff 0 = 1) :
    ((g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i) * ((X - 1) * h + C c)).coeff 0
      = ((X - 1) * h + C c).coeff 0 := by
  rw [mul_coeff_zero, mul_coeff_zero]
  have : (∑ i ∈ range n, (X : ℤ[X]) ^ i).coeff 0 = 1 := by
    rw [finsetSum_coeff]
    rw [Finset.sum_eq_single 0]
    · simp
    · intro b _ hb; simp [coeff_X_pow, Ne.symm hb]
    · intro h0; exact absurd (Finset.mem_range.mpr (by omega)) h0
  rw [this, hg0]; ring


/-- `ℓ¹`-norm of the coefficients. -/
def norm1 (g : ℤ[X]) : ℤ := ∑ i ∈ range (g.natDegree + 1), |g.coeff i|

theorem coeff_geom (n b : ℕ) :
    (∑ i ∈ range n, (X : ℤ[X]) ^ i).coeff b = if b < n then 1 else 0 := by
  rw [finsetSum_coeff]
  simp only [coeff_X_pow]
  split_ifs with h
  · rw [Finset.sum_eq_single b]
    · simp
    · intro i _ hi; simp [Ne.symm hi]
    · intro hb; exact absurd (Finset.mem_range.mpr h) hb
  · apply Finset.sum_eq_zero
    intro i hi; have := Finset.mem_range.mp hi
    simp; omega

theorem sum_abs_le_norm1 (g : ℤ[X]) (j : ℕ) :
    ∑ i ∈ range (j + 1), |g.coeff i| ≤ norm1 g := by
  unfold norm1
  rcases le_or_gt j g.natDegree with h | h
  · apply Finset.sum_le_sum_of_subset_of_nonneg
    · intro i hi; simp at hi ⊢; omega
    · intro i _ _; exact abs_nonneg _
  · rw [← Finset.sum_range_add_sum_Ico _ (show g.natDegree + 1 ≤ j + 1 by omega)]
    have : ∑ i ∈ Finset.Ico (g.natDegree + 1) (j + 1), |g.coeff i| = 0 := by
      apply Finset.sum_eq_zero
      intro i hi; simp at hi
      rw [coeff_eq_zero_of_natDegree_lt (by omega)]; simp
    rw [this, add_zero]

/-- Each coefficient of `G = g' (1 + ⋯ + X^{n-1})` is bounded by `‖g'‖₁`. -/
theorem abs_coeff_G_le (g' : ℤ[X]) (n j : ℕ) :
    |(g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i).coeff j| ≤ norm1 g' := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  calc |∑ k ∈ range (j + 1), g'.coeff k * (∑ i ∈ range n, (X : ℤ[X]) ^ i).coeff (j - k)|
      ≤ ∑ k ∈ range (j + 1), |g'.coeff k * (∑ i ∈ range n, (X : ℤ[X]) ^ i).coeff (j - k)| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ k ∈ range (j + 1), |g'.coeff k| := by
        apply Finset.sum_le_sum; intro k _
        rw [coeff_geom, abs_mul]
        split_ifs <;> simp
    _ ≤ norm1 g' := sum_abs_le_norm1 g' j

/-- Coefficient formula and the bound `|e_j| ≤ |(Xⁿ g'h)_j - (g'h)_j| + |c|·‖g'‖₁`. -/
theorem reduction_coeff_bound (h g' : ℤ[X]) (c : ℤ) (n j : ℕ) :
    |((g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i) * ((X - 1) * h + C c)).coeff j|
      ≤ |(X ^ n * (g' * h)).coeff j - (g' * h).coeff j| + |c| * norm1 g' := by
  rw [reduction_identity, coeff_add, coeff_sub, coeff_C_mul]
  set G := g' * ∑ i ∈ range n, (X : ℤ[X]) ^ i
  have hG := abs_coeff_G_le g' n j
  have h1 := abs_add_le ((X ^ n * (g' * h)).coeff j - (g' * h).coeff j) (c * G.coeff j)
  have h2 : |c * G.coeff j| ≤ |c| * norm1 g' := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left hG (abs_nonneg c)
  linarith
end HRP
