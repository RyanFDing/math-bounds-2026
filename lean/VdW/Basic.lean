/-!
# Shared definitions for the van der Waerden 3-AP certificates

Convention (arXiv 2611.41715 / repository checkers `prestige-combo/verify/vdw_verify.py`):
a witness for `W(r,3) > n` is a colouring of the integers `1..n` with `r` colours and no
monochromatic 3-term arithmetic progression `a, a+d, a+2d` (`d >= 1`, all inside `1..n`).
Here positions are 0-based (`i` stands for the integer `i+1`); the property is translation
invariant so this is the same statement. The colouring is stored as one natural number `N`
holding the colours as base-32 digits (digit `i` = colour of position `i`, digits
`0-9a-v` as in the txt files), decoded by shift-and-mask.
-/
namespace VdW

/-- colour digit `i` of the packed number `N` -/
def digit (N i : Nat) : Nat := (N >>> (5 * i)) &&& 31

/-- structural "for all i < n" (kernel friendly) -/
def allLt : Nat → (Nat → Bool) → Bool
  | 0, _ => true
  | m + 1, p => allLt m p && p m

theorem allLt_spec {p : Nat → Bool} : ∀ {n}, allLt n p = true → ∀ i, i < n → p i = true := by
  intro n
  induction n with
  | zero => intro _ i hi; omega
  | succ m ih =>
    intro h i hi
    simp only [allLt, Bool.and_eq_true] at h
    by_cases him : i = m
    · subst him; exact h.2
    · exact ih h.1 i (by omega)

/-- bitmask of the positions `< m` whose digit equals `k` -/
def maskGo (N k : Nat) : Nat → Nat
  | 0 => 0
  | m + 1 => maskGo N k m ||| (if digit N m == k then 2 ^ m else 0)

theorem maskGo_bit (N k : Nat) : ∀ m i, (maskGo N k m).testBit i = (decide (i < m) && (digit N i == k)) := by
  intro m
  induction m with
  | zero => intro i; simp [maskGo]
  | succ m ih =>
    intro i
    simp only [maskGo, Nat.testBit_or, ih]
    by_cases him : i = m
    · subst him
      by_cases hc : digit N i == k
      · simp [hc]
      · simp [hc]
    · have h1 : ¬ (m = i) := fun h => him h.symm
      have e : decide (i < m + 1) = decide (i < m) := decide_eq_decide.mpr (by omega)
      by_cases hc : digit N m == k
      · simp [hc, h1]
        rw [e]
      · simp [hc]
        rw [e]

/-- one colour class: no `a` with `a, a+d, a+2d` all in the class -/
def colourOk (N n k : Nat) : Bool :=
  allLt n fun d => d == 0 ||
    (maskGo N k n &&& (maskGo N k n >>> d) &&& (maskGo N k n >>> (2 * d))) == 0

def allOk (N n r : Nat) : Bool := allLt r (colourOk N n)

def inRange (N n r : Nat) : Bool := allLt n fun i => decide (digit N i < r)

theorem inRange_spec {N n r : Nat} (h : inRange N n r = true) (i : Nat) (hi : i < n) :
    digit N i < r := by
  simpa using allLt_spec h i hi

theorem allOk_spec {N n r : Nat} (hr : inRange N n r = true) (h : allOk N n r = true)
    (a d : Nat) (hd : 0 < d) (ha : a + 2 * d < n) :
    ¬ (digit N a = digit N (a + d) ∧ digit N (a + d) = digit N (a + 2 * d)) := by
  rintro ⟨h1, h2⟩
  have hk := inRange_spec hr a (by omega)
  have hc := allLt_spec h (digit N a) hk
  simp only [colourOk] at hc
  have hd' := allLt_spec hc d (by omega)
  have hd0 : (d == 0) = false := by simp; omega
  simp only [hd0, Bool.false_or, beq_iff_eq] at hd'
  have hb := congrArg (fun x => Nat.testBit x a) hd'
  simp only [Nat.testBit_and, Nat.testBit_shiftRight, maskGo_bit, Nat.zero_testBit] at hb
  have e1 : d + a = a + d := Nat.add_comm d a
  have e2 : 2 * d + a = a + 2 * d := Nat.add_comm _ _
  have h3 : digit N (a + 2 * d) = digit N a := by rw [← h2, ← h1]
  have h4 : digit N (a + d) = digit N a := h1.symm
  rw [e1, e2, h3, h4] at hb
  simp [ show a < n by omega, show a + d < n by omega, show a + 2 * d < n by omega] at hb

/-- The colouring `Fin n → Fin r` obtained from the packed digits. -/
def colouring (N n r : Nat) (h : inRange N n r = true) : Fin n → Fin r :=
  fun i => ⟨digit N i.1, inRange_spec h i.1 i.2⟩

theorem no_mono_3AP (N n r : Nat) (hr : inRange N n r = true) (hd : allOk N n r = true)
    (a d : Nat) (hd0 : 0 < d) (h : a + 2 * d < n) :
    ¬ (colouring N n r hr ⟨a, by omega⟩ = colouring N n r hr ⟨a + d, by omega⟩ ∧
       colouring N n r hr ⟨a + d, by omega⟩ = colouring N n r hr ⟨a + 2 * d, by omega⟩) := by
  intro ⟨h1, h2⟩
  apply allOk_spec hr hd a d hd0 h
  simp only [colouring, Fin.mk.injEq] at h1 h2
  exact ⟨h1, h2⟩

end VdW
