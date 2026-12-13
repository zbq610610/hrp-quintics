import HRPml.Certs.D4Q3_0
/-! All 116 certificates for d4_q3, checked by the kernel (`decide +kernel`). -/
namespace HRP.D4Q3
set_option maxRecDepth 100000
def certs : List (List Int × List Int) := c0_0 ++ (c0_1)
theorem all_hrp : ∀ c ∈ certs, HasHRP 3 c.1 :=
  List.forall_mem_append.mpr ⟨c0_0_ok, c0_1_ok⟩
end HRP.D4Q3
