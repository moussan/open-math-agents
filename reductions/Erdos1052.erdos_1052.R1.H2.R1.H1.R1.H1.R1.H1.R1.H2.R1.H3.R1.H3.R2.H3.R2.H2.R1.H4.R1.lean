import OMAReductions.R_Erdos1052_erdos_1052_R1_H2_R1_H1_R1_H1_R1_H1_R1_H2_R1_H3_R1_H3_R2_H3_R2_H2_R1

/-! Split the finite prime-support exclusion according to which primes occur below the indicated cutoffs. The branches come from the exhaustive search in PR #138833. -/
-- Credit: @Moussan

namespace OMA.R_Erdos1052_erdos_1052_R1_H2_R1_H1_R1_H1_R1_H1_R1_H2_R1_H3_R1_H3_R2_H3_R2_H2_R1_H4_R1

open scoped BigOperators

def H1 : Prop :=
  ∀ P : Finset ℕ,
    (∀ p ∈ P, p.Prime ∧ 3 < p ∧ p ∉ ({23,137,547} : Finset ℕ)) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, c ∣ p + 1 → c ∈ P) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ∀ q ∈ P,
      c ∣ p + 1 → c ∣ q + 1 → p = q) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ¬ c * c ∣ p + 1) →
    (¬ 3 ^ 5 ∣ ∏ p ∈ P, (p + 1)) →
    (243 / 128 : ℚ) / (1 + 1 / (2 : ℚ) ^ 128) ≤
      (∏ p ∈ P, (1 + 1 / (p : ℚ))) →
    (∏ p ∈ P, (1 + 1 / (p : ℚ))) < 243 / 128 →
    P.filter (· ≤ 47) = ({5, 7, 11, 13, 19, 31, 43, 47} : Finset ℕ) →
    P.filter (· ≤ 607) ≠ ({5, 7, 11, 13, 19, 31, 43, 47, 61, 103, 127, 607} : Finset ℕ) →
    P.filter (· ≤ 383) ≠ ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383} : Finset ℕ) →
    False

def H2 : Prop :=
  ∀ P : Finset ℕ,
    (∀ p ∈ P, p.Prime ∧ 3 < p ∧ p ∉ ({23,137,547} : Finset ℕ)) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, c ∣ p + 1 → c ∈ P) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ∀ q ∈ P,
      c ∣ p + 1 → c ∣ q + 1 → p = q) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ¬ c * c ∣ p + 1) →
    (¬ 3 ^ 5 ∣ ∏ p ∈ P, (p + 1)) →
    (243 / 128 : ℚ) / (1 + 1 / (2 : ℚ) ^ 128) ≤
      (∏ p ∈ P, (1 + 1 / (p : ℚ))) →
    (∏ p ∈ P, (1 + 1 / (p : ℚ))) < 243 / 128 →
    P.filter (· ≤ 47) = ({5, 7, 11, 13, 19, 31, 43, 47} : Finset ℕ) →
    P.filter (· ≤ 607) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 103, 127, 607} : Finset ℕ) →
    False

def H3 : Prop :=
  ∀ P : Finset ℕ,
    (∀ p ∈ P, p.Prime ∧ 3 < p ∧ p ∉ ({23,137,547} : Finset ℕ)) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, c ∣ p + 1 → c ∈ P) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ∀ q ∈ P,
      c ∣ p + 1 → c ∣ q + 1 → p = q) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ¬ c * c ∣ p + 1) →
    (¬ 3 ^ 5 ∣ ∏ p ∈ P, (p + 1)) →
    (243 / 128 : ℚ) / (1 + 1 / (2 : ℚ) ^ 128) ≤
      (∏ p ∈ P, (1 + 1 / (p : ℚ))) →
    (∏ p ∈ P, (1 + 1 / (p : ℚ))) < 243 / 128 →
    P.filter (· ≤ 47) = ({5, 7, 11, 13, 19, 31, 43, 47} : Finset ℕ) →
    P.filter (· ≤ 383) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383} : Finset ℕ) →
    P.filter (· ≤ 4831) ≠ ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383, 751, 1531, 1951, 3061, 4831} : Finset ℕ) →
    False

def H4 : Prop :=
  ∀ P : Finset ℕ,
    (∀ p ∈ P, p.Prime ∧ 3 < p ∧ p ∉ ({23,137,547} : Finset ℕ)) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, c ∣ p + 1 → c ∈ P) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ∀ q ∈ P,
      c ∣ p + 1 → c ∣ q + 1 → p = q) →
    (∀ c : ℕ, c.Prime → c ≠ 2 → c ≠ 3 → ∀ p ∈ P, ¬ c * c ∣ p + 1) →
    (¬ 3 ^ 5 ∣ ∏ p ∈ P, (p + 1)) →
    (243 / 128 : ℚ) / (1 + 1 / (2 : ℚ) ^ 128) ≤
      (∏ p ∈ P, (1 + 1 / (p : ℚ))) →
    (∏ p ∈ P, (1 + 1 / (p : ℚ))) < 243 / 128 →
    P.filter (· ≤ 47) = ({5, 7, 11, 13, 19, 31, 43, 47} : Finset ℕ) →
    P.filter (· ≤ 383) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383} : Finset ℕ) →
    P.filter (· ≤ 4831) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383, 751, 1531, 1951, 3061, 4831} : Finset ℕ) →
    False

theorem main : H1 → H2 → H3 → H4 → OMA.R_Erdos1052_erdos_1052_R1_H2_R1_H1_R1_H1_R1_H1_R1_H2_R1_H3_R1_H3_R2_H3_R2_H2_R1.H4 := by
  classical
  intro case1 case2 case3 case4 P prime closed unique squarefree budget lower upper prior1
  by_cases at1 : P.filter (· ≤ 607) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 103, 127, 607} : Finset ℕ)
  · exact case2 P prime closed unique squarefree budget lower upper prior1 at1
  by_cases at2 : P.filter (· ≤ 383) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383} : Finset ℕ)
  · by_cases deep : P.filter (· ≤ 4831) = ({5, 7, 11, 13, 19, 31, 43, 47, 61, 127, 151, 383, 751, 1531, 1951, 3061, 4831} : Finset ℕ)
    · exact case4 P prime closed unique squarefree budget lower upper prior1 at2 deep
    · exact case3 P prime closed unique squarefree budget lower upper prior1 at2 deep
  exact case1 P prime closed unique squarefree budget lower upper prior1 at1 at2

end OMA.R_Erdos1052_erdos_1052_R1_H2_R1_H1_R1_H1_R1_H1_R1_H2_R1_H3_R1_H3_R2_H3_R2_H2_R1_H4_R1
