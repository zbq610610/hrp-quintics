import HRPml.Bridge
import HRPml.D4Q3
import HRPml.D5Q3
import HRPml.D5Q4
import HRPml.D5Q5
import HRPml.D5Q6
import HRPml.D5Q7
import HRPml.D5Q8
/-! The exhaustive certificates, stated for Mathlib polynomials. -/
open Polynomial
namespace HRP

theorem d4_q3 : ∀ c ∈ D4Q3.certs, MHasHRP 3 (toPoly c.1) :=
  fun c h => (D4Q3.all_hrp c h).toM (by norm_num)
theorem d5_q3 : ∀ c ∈ D5Q3.certs, MHasHRP 3 (toPoly c.1) :=
  fun c h => (D5Q3.all_hrp c h).toM (by norm_num)
theorem d5_q4 : ∀ c ∈ D5Q4.certs, MHasHRP 4 (toPoly c.1) :=
  fun c h => (D5Q4.all_hrp c h).toM (by norm_num)
theorem d5_q5 : ∀ c ∈ D5Q5.certs, MHasHRP 5 (toPoly c.1) :=
  fun c h => (D5Q5.all_hrp c h).toM (by norm_num)
theorem d5_q6 : ∀ c ∈ D5Q6.certs, MHasHRP 6 (toPoly c.1) :=
  fun c h => (D5Q6.all_hrp c h).toM (by norm_num)
theorem d5_q7 : ∀ c ∈ D5Q7.certs, MHasHRP 7 (toPoly c.1) :=
  fun c h => (D5Q7.all_hrp c h).toM (by norm_num)
theorem d5_q8 : ∀ c ∈ D5Q8.certs, MHasHRP 8 (toPoly c.1) :=
  fun c h => (D5Q8.all_hrp c h).toM (by norm_num)

end HRP
