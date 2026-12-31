import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.MetricSpace.Pseudo.Lemmas
import Mathlib.Tactic.Linarith.Frontend
import Mathlib.Tactic.NormNum

/- The real-time composition core. Time is local to one half-cycle.
   Progress is voltage for a rise and 1000 minus voltage for a fall, in mV.
   Assumptions local to a cell still have to be checked by the electrical proof. -/
open Set
namespace Tree

-- Substitute any three loaded child responses in the velocity row of a branch.
theorem eliminate {c b0 b1 b2 y z0 z1 z2 a0 a1 a2 d0 d1 d2 f : ℝ}
    (row : c*y = f - b0*z0 - b1*z1 - b2*z2)
    (p0 : z0 = a0 - d0*y) (p1 : z1 = a1 - d1*y) (p2 : z2 = a2 - d2*y) :
    (c-b0*d0-b1*d1-b2*d2)*y = f-b0*a0-b1*a1-b2*a2 := by
  rw [p0,p1,p2] at row
  linarith only [row]

-- A clock table stores implications between levels, even in the presence of retreat.
def Lag (x : ℝ → ℝ) (T a b d : ℝ) : Prop :=
  ∀ s t : ℝ, 0 ≤ s → s ≤ t → t ≤ T → a ≤ x s → s + d ≤ t → b ≤ x t

theorem past {x : ℝ → ℝ} {T a b d s t : ℝ} (h : Lag x T a b d)
    (hs : 0 ≤ s) (st : s ≤ t) (ht : t ≤ T) (low : x t < b)
    (age : s + d ≤ t) : x s < a :=
  lt_of_not_ge fun e => not_le_of_gt low (h s t hs st ht e age)

theorem transfer {x y : ℝ → ℝ} {T i k j b d e : ℝ}
    (inv : ∀ t ∈ Icc 0 T, x t < k → y t < i)
    (waitX : Lag x T k j d)
    (flow : ∀ s t : ℝ, 0 ≤ s → s ≤ t → t ≤ T → i ≤ y s →
      (∀ u ∈ Icc s t, s+d ≤ u → j ≤ x u) → s+e ≤ t → b ≤ y t) :
    Lag y T i b e := by
  intro s t hs st ht v age
  have hx : k ≤ x s := le_of_not_gt fun f => not_lt_of_ge v (inv s ⟨hs,st.trans ht⟩ f)
  exact flow s t hs st ht v
    (fun u h su => waitX s u hs h.1 (h.2.trans ht) hx su) age

-- A time-dependent voltage barrier is used only in the strip just past its wall.
theorem wall (x : ℝ → ℝ) (c : Continuous x) {s t k b : ℝ}
    (st : s ≤ t) (start : x s ≤ k) (kb : k < b)
    (inward : ∀ u v : ℝ, s ≤ u → u ≤ v → v ≤ t →
      (∀ r ∈ Icc u v, x r ∈ Icc k b) → x v ≤ x u) :
    x t ≤ k := by
  by_contra! bad
  let m := min b (x t)
  have km : k < m := lt_min kb bad
  let L := Icc s t ∩ {z | x z = m}
  have cl : IsCompact L := isCompact_Icc.inter_right (isClosed_eq c continuous_const)
  obtain ⟨a,ha,ea⟩ := intermediate_value_Icc st c.continuousOn
    (show m ∈ Icc (x s) (x t) from ⟨start.trans km.le,min_le_right _ _⟩)
  obtain ⟨v,hv,first⟩ := cl.exists_isMinOn ⟨a,ha,ea⟩ continuousOn_id
  have ev : x v = m := hv.2
  let S := Icc s v ∩ {z | x z = k}
  have cs : IsCompact S := isCompact_Icc.inter_right (isClosed_eq c continuous_const)
  obtain ⟨w,hw,ew⟩ := intermediate_value_Icc hv.1.1 c.continuousOn
    (show k ∈ Icc (x s) (x v) from ⟨start,km.le.trans ev.ge⟩)
  obtain ⟨u,hu,last⟩ := cs.exists_isMaxOn ⟨w,hw,ew⟩ continuousOn_id
  have eu : x u = k := hu.2
  apply not_le_of_gt km
  rw [← ev, ← eu]
  apply inward u v hu.1.1 hu.1.2 hv.1.2
  rintro r ⟨ur,rv⟩
  constructor
  · by_contra! f
    obtain ⟨z,hz,ez⟩ := intermediate_value_Icc rv c.continuousOn
      (show k ∈ Icc (x r) (x v) from ⟨f.le,km.le.trans ev.ge⟩)
    have zu : z ≤ u := last ⟨⟨(hu.1.1.trans ur).trans hz.1,hz.2⟩,ez⟩
    have eq : r = z := le_antisymm hz.1 (zu.trans ur)
    exact f.ne (eq.symm ▸ ez)
  · by_contra! f
    obtain ⟨z,hz,ez⟩ := intermediate_value_Icc (hu.1.1.trans ur) c.continuousOn
      (show m ∈ Icc (x s) (x r) from ⟨start.trans km.le,(min_le_left _ _).trans f.le⟩)
    have vz : v ≤ z := first ⟨⟨hz.1,(hz.2.trans rv).trans hv.1.2⟩,ez⟩
    have eq : r = z := le_antisymm (rv.trans vz) hz.2
    exact not_le_of_gt f (eq.symm ▸ (ez.le.trans (min_le_left b (x t))))


-- One permanent-deadline update. At times when a circuit velocity inclusion
-- gives a positive rate throughout [a,b], integrate to get the drift hypothesis.
-- No monotonicity elsewhere is needed. The strip also protects the new floor.
theorem binStep (x : ℝ → ℝ) (cn : Continuous (fun t => -x t))
    {s t a b rate : ℝ} (st : s ≤ t) (ab : a < b) (hr : 0 ≤ rate)
    (floor : ∀ r ∈ Icc s t, a ≤ x r)
    (time : b - a ≤ rate * (t - s))
    (drift : ∀ u v : ℝ, s ≤ u → u ≤ v → v ≤ t →
      (∀ r ∈ Icc u v, x r ∈ Icc a b) → rate * (v - u) ≤ x v - x u) :
    b ≤ x t := by
  by_cases h : ∀ r ∈ Icc s t, x r ≤ b
  · have q := drift s t le_rfl st le_rfl (fun r e => ⟨floor r e,h r e⟩)
    linarith [floor s ⟨le_rfl,st⟩]
  push_neg at h
  obtain ⟨z,hz,hx⟩ := h
  have q := wall (fun r => -x r) cn (k := -b) (b := -a) hz.2
    (neg_le_neg hx.le) (neg_lt_neg ab) (by
      intro u v zu uv vt localBand
      have step := drift u v (hz.1.trans zu) uv vt (by
        intro r e
        have hr' := localBand r e
        exact ⟨le_of_neg_le_neg hr'.2,le_of_neg_le_neg hr'.1⟩)
      exact neg_le_neg (by linarith [mul_nonneg hr (sub_nonneg.mpr uv)]))
  exact le_of_neg_le_neg q

theorem lagChain {x : ℝ → ℝ} {T i j k d e : ℝ}
    (hd : 0 ≤ d) (he : 0 ≤ e) (a : Lag x T i j d) (b : Lag x T j k e) :
    Lag x T i k (d+e) := by
  intro u v u0 uv vt xu age
  have ud : u ≤ u+d := by linarith
  have dv : u+d ≤ v := by linarith
  have h := a u (u+d) u0 ud (dv.trans vt) xu le_rfl
  exact b (u+d) v (u0.trans ud) dv vt h (by linarith)

-- An explicit clock distribution tree. Depth 0 is the external source.
def count (n : ℕ) := 3^(n-1)
def parent (n i : ℕ) := if n = 0 then 0 else i / 3
theorem parent_ok {n i : ℕ} (h : i < count (n+1)) : parent n i < count n := by
  cases n with
  | zero => simp [parent,count]
  | succ n =>
    simp [parent, count] at h ⊢
    rw [pow_succ] at h
    exact (Nat.div_lt_iff_lt_mul (by decide : 0 < 3)).2 h

def Rows (d : ℕ) (P : ℕ → ℕ → Prop) : Prop :=
  ∀ n ≤ d, ∀ i < count n, P n i

-- All local proofs may assume the ENTIRE set of coupled guards, strictly
-- before the tested endpoint. Supplies, loads and children may be different.
-- No independence of siblings' trajectories, and no unique solution, is used.
theorem compose {d : ℕ} {T : ℝ}
    (guard cert : ℕ → ℕ → ℝ → Prop)
    (closed : IsClosed {t | ¬ Rows d (fun n i => guard n i t)})
    (root : ∀ t ∈ Icc 0 T, ∀ i < count 0, guard 0 i t ∧ cert 0 i t)
    (step : ∀ t ∈ Icc 0 T,
      (∀ s ∈ Ico 0 t, Rows d (fun n i => guard n i s)) →
      ∀ n < d, ∀ i < count (n+1), cert n (parent n i) t →
          guard (n+1) i t ∧ cert (n+1) i t) :
    ∀ t ∈ Icc 0 T, Rows d (fun n i => guard n i t ∧ cert n i t) := by
  have sweep (t : ℝ) (ht : t ∈ Icc 0 T)
      (h : ∀ s ∈ Ico 0 t, Rows d (fun n i => guard n i s)) :
      Rows d (fun n i => guard n i t ∧ cert n i t) := by
    intro n
    induction n with
    | zero => exact fun _ => root t ht
    | succ n ih =>
      intro hn i hi
      exact step t ht h n hn i hi (ih (Nat.le_of_succ_le hn) _ (parent_ok hi)).2
  have safe (s : ℝ) (hs : s ∈ Icc 0 T) : Rows d (fun n i => guard n i s) := by
    by_contra f
    have cp := (isCompact_Icc (a := (0 : ℝ)) (b := T)).inter_right closed
    obtain ⟨v,hv,first⟩ := cp.exists_isMinOn ⟨s,hs,f⟩ continuousOn_id
    have prev : ∀ u ∈ Ico 0 v, Rows d (fun n i => guard n i u) := by
      intro u hu
      by_contra fail
      have vu : v ≤ u := first ⟨⟨hu.1,hu.2.le.trans hv.1.2⟩,fail⟩
      exact not_le_of_gt hu.2 vu
    exact hv.2 (fun n hn i hi => (sweep v hv.1 prev n hn i hi).1)
  exact fun t ht => sweep t ht (fun s hs => safe s ⟨hs.1,hs.2.le.trans ht.2⟩)

theorem size : count 10 = 19683 ∧
    2 * (count 1 + count 2 + count 3 + count 4 + count 5 +
         count 6 + count 7 + count 8 + count 9 + count 10) = 59048 := by decide
end Tree
#print axioms Tree.eliminate
#print axioms Tree.transfer
#print axioms Tree.past
#print axioms Tree.wall
#print axioms Tree.compose
#print axioms Tree.size
#print axioms Tree.parent_ok
#print axioms Tree.binStep
#print axioms Tree.lagChain
