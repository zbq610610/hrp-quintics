import HRPml.Certs.D5Q3_0
/-! All 392 certificates for d5_q3, checked by the kernel (`decide +kernel`). -/
namespace HRP.D5Q3
set_option maxRecDepth 100000
def certs : List (List Int × List Int) := c0_0 ++ (c0_1 ++ (c0_2 ++ (c0_3)))
theorem all_hrp : ∀ c ∈ certs, HasHRP 3 c.1 :=
  List.forall_mem_append.mpr ⟨c0_0_ok, List.forall_mem_append.mpr ⟨c0_1_ok, List.forall_mem_append.mpr ⟨c0_2_ok, c0_3_ok⟩⟩⟩
end HRP.D5Q3
