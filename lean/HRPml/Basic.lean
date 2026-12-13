/-!
# Height reducing property (HRP): definitions and a verified checker

Polynomials are lists of integer coefficients, **lowest degree first**.
`f` has the HRP with respect to `q` if some `g` gives
`g * f = ± q + b₁ x + ⋯ + b_{k-1} x^{k-1} + x^k` with `|bᵢ| ≤ q - 1`
(Kirat–Lau–Rao; this is the criterion that makes the CC self-affine tile connected).
-/
namespace HRP

/-- Coefficient-wise sum. -/
def padd : List Int → List Int → List Int
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: padd p q

/-- Product of polynomials (lowest degree first). -/
def pmul : List Int → List Int → List Int
  | [], _ => []
  | a :: p, q => padd (q.map (a * ·)) (0 :: pmul p q)

/-- Evaluation, used to tie `pmul` to the usual product. -/
def eval (x : Int) : List Int → Int
  | [] => 0
  | a :: p => a + x * eval x p

theorem eval_padd (x : Int) : ∀ p q, eval x (padd p q) = eval x p + eval x q
  | [], q => by simp [padd, eval]
  | a :: p, [] => by simp [padd, eval]
  | a :: p, b :: q => by
      simp only [padd, eval, eval_padd x p q]; grind

theorem eval_map_mul (x a : Int) : ∀ q, eval x (q.map (a * ·)) = a * eval x q
  | [] => by simp [eval]
  | b :: q => by simp only [List.map, eval, eval_map_mul x a q]; grind

/-- `pmul` really is polynomial multiplication. -/
theorem eval_pmul (x : Int) : ∀ p q, eval x (pmul p q) = eval x p * eval x q
  | [], q => by simp [pmul, eval]
  | a :: p, q => by
      simp only [pmul, eval_padd, eval_map_mul, eval, eval_pmul x p q]; grind

/-- The "middle" coefficients b₁,…,b_{k-1}. -/
def middle (h : List Int) : List Int := (h.drop 1).dropLast

/-- `h` has the shape `±q + b₁x + ⋯ + x^k`, `|bᵢ| ≤ q-1`, `k ≥ 1`. -/
structure HRPForm (q : Nat) (h : List Int) : Prop where
  len   : 2 ≤ h.length
  const : h.head? = some (q : Int) ∨ h.head? = some (-(q : Int))
  monic : h.getLast? = some 1
  small : ∀ b ∈ middle h, b.natAbs ≤ q - 1

/-- `f` has the height reducing property for `q`. -/
def HasHRP (q : Nat) (f : List Int) : Prop := ∃ g : List Int, HRPForm q (pmul g f)

/-- Executable test. -/
def checkForm (q : Nat) (h : List Int) : Bool :=
  decide (2 ≤ h.length) &&
  (h.head? == some (q : Int) || h.head? == some (-(q : Int))) &&
  (h.getLast? == some 1) &&
  (middle h).all (fun b => decide (b.natAbs ≤ q - 1))

theorem checkForm_sound {q : Nat} {h : List Int} (hc : checkForm q h = true) :
    HRPForm q h := by
  simp only [checkForm, Bool.and_eq_true, decide_eq_true_eq, Bool.or_eq_true, beq_iff_eq,
    List.all_eq_true] at hc
  obtain ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩ := hc
  exact ⟨h1, h2, h3, h4⟩

/-- A certificate: polynomial `f` together with a multiplier `g`. -/
def checkCert (q : Nat) (f g : List Int) : Bool := checkForm q (pmul g f)

theorem checkCert_sound {q : Nat} {f g : List Int} (hc : checkCert q f g = true) :
    HasHRP q f := ⟨g, checkForm_sound hc⟩

/-- Batch version used for the finite computations. -/
theorem all_sound {q : Nat} {L : List (List Int × List Int)}
    (hc : L.all (fun c => checkCert q c.1 c.2) = true) :
    ∀ c ∈ L, HasHRP q c.1 := by
  intro c hm
  rw [List.all_eq_true] at hc
  exact checkCert_sound (hc c hm)

/-- Sanity check: `f = x³ - x² ... ` style example, `(x+1)(x-1) = x² - 1`. -/
example : pmul [1, 1] [-1, 1] = [-1, 0, 1] := by decide

end HRP

namespace HRP
/-- Parse `"a,b,c"` into integers (used to load large certificate tables quickly). -/
def parseInts (s : String) : List Int :=
  (s.splitOn ",").filterMap (fun t => t.trimAscii.toString.toInt?)

/-- Parse `"f1|g1;f2|g2;…"` into certificate pairs. -/
def parseCerts (s : String) : List (List Int × List Int) :=
  (s.splitOn ";").filterMap fun t =>
    match t.splitOn "|" with
    | [a, b] => some (parseInts a, parseInts b)
    | _ => none
end HRP
