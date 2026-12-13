import HRPml.Certs.D5Q5_0
import HRPml.Certs.D5Q5_1
import HRPml.Certs.D5Q5_2
import HRPml.Certs.D5Q5_3
/-! All 3869 certificates for d5_q5, checked by the kernel (`decide +kernel`). -/
namespace HRP.D5Q5
set_option maxRecDepth 100000
def certs : List (List Int × List Int) := c0_0 ++ (c0_1 ++ (c0_2 ++ (c0_3 ++ (c0_4 ++ (c0_5 ++ (c0_6 ++ (c0_7 ++ (c0_8 ++ (c0_9 ++ (c1_0 ++ (c1_1 ++ (c1_2 ++ (c1_3 ++ (c1_4 ++ (c1_5 ++ (c1_6 ++ (c1_7 ++ (c1_8 ++ (c1_9 ++ (c2_0 ++ (c2_1 ++ (c2_2 ++ (c2_3 ++ (c2_4 ++ (c2_5 ++ (c2_6 ++ (c2_7 ++ (c2_8 ++ (c2_9 ++ (c3_0 ++ (c3_1 ++ (c3_2 ++ (c3_3 ++ (c3_4 ++ (c3_5 ++ (c3_6 ++ (c3_7 ++ (c3_8))))))))))))))))))))))))))))))))))))))
theorem all_hrp : ∀ c ∈ certs, HasHRP 5 c.1 :=
  List.forall_mem_append.mpr ⟨c0_0_ok, List.forall_mem_append.mpr ⟨c0_1_ok, List.forall_mem_append.mpr ⟨c0_2_ok, List.forall_mem_append.mpr ⟨c0_3_ok, List.forall_mem_append.mpr ⟨c0_4_ok, List.forall_mem_append.mpr ⟨c0_5_ok, List.forall_mem_append.mpr ⟨c0_6_ok, List.forall_mem_append.mpr ⟨c0_7_ok, List.forall_mem_append.mpr ⟨c0_8_ok, List.forall_mem_append.mpr ⟨c0_9_ok, List.forall_mem_append.mpr ⟨c1_0_ok, List.forall_mem_append.mpr ⟨c1_1_ok, List.forall_mem_append.mpr ⟨c1_2_ok, List.forall_mem_append.mpr ⟨c1_3_ok, List.forall_mem_append.mpr ⟨c1_4_ok, List.forall_mem_append.mpr ⟨c1_5_ok, List.forall_mem_append.mpr ⟨c1_6_ok, List.forall_mem_append.mpr ⟨c1_7_ok, List.forall_mem_append.mpr ⟨c1_8_ok, List.forall_mem_append.mpr ⟨c1_9_ok, List.forall_mem_append.mpr ⟨c2_0_ok, List.forall_mem_append.mpr ⟨c2_1_ok, List.forall_mem_append.mpr ⟨c2_2_ok, List.forall_mem_append.mpr ⟨c2_3_ok, List.forall_mem_append.mpr ⟨c2_4_ok, List.forall_mem_append.mpr ⟨c2_5_ok, List.forall_mem_append.mpr ⟨c2_6_ok, List.forall_mem_append.mpr ⟨c2_7_ok, List.forall_mem_append.mpr ⟨c2_8_ok, List.forall_mem_append.mpr ⟨c2_9_ok, List.forall_mem_append.mpr ⟨c3_0_ok, List.forall_mem_append.mpr ⟨c3_1_ok, List.forall_mem_append.mpr ⟨c3_2_ok, List.forall_mem_append.mpr ⟨c3_3_ok, List.forall_mem_append.mpr ⟨c3_4_ok, List.forall_mem_append.mpr ⟨c3_5_ok, List.forall_mem_append.mpr ⟨c3_6_ok, List.forall_mem_append.mpr ⟨c3_7_ok, c3_8_ok⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩⟩
end HRP.D5Q5
