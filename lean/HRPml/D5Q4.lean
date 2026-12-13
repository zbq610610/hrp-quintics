import HRPml.Certs.D5Q4_0
import HRPml.Certs.D5Q4_1
/-! All 1464 certificates for d5_q4, checked by the kernel (`decide +kernel`). -/
namespace HRP.D5Q4
set_option maxRecDepth 100000
def certs : List (List Int × List Int) := c0_0 ++ (c0_1 ++ (c0_2 ++ (c0_3 ++ (c0_4 ++ (c0_5 ++ (c0_6 ++ (c0_7 ++ (c0_8 ++ (c0_9 ++ (c1_0 ++ (c1_1 ++ (c1_2 ++ (c1_3 ++ (c1_4))))))))))))))
theorem all_hrp : ∀ c ∈ certs, HasHRP 4 c.1 :=
  List.forall_mem_append.mpr ⟨c0_0_ok, List.forall_mem_append.mpr ⟨c0_1_ok, List.forall_mem_append.mpr ⟨c0_2_ok, List.forall_mem_append.mpr ⟨c0_3_ok, List.forall_mem_append.mpr ⟨c0_4_ok, List.forall_mem_append.mpr ⟨c0_5_ok, List.forall_mem_append.mpr ⟨c0_6_ok, List.forall_mem_append.mpr ⟨c0_7_ok, List.forall_mem_append.mpr ⟨c0_8_ok, List.forall_mem_append.mpr ⟨c0_9_ok, List.forall_mem_append.mpr ⟨c1_0_ok, List.forall_mem_append.mpr ⟨c1_1_ok, List.forall_mem_append.mpr ⟨c1_2_ok, List.forall_mem_append.mpr ⟨c1_3_ok, c1_4_ok⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩
end HRP.D5Q4
