import Tree

open Set
namespace Tree

def Band (x : ℝ → ℝ) (T : ℝ) : Prop :=
  ∀ a b : ℝ, 0 ≤ a → a < b → b ≤ T →
    (∀ r ∈ Icc a b, x r ∈ Icc (495:ℝ) 505) → x a < x b

theorem unique500 {x : ℝ → ℝ} (c : Continuous x) {T : ℝ} (v : Band x T)
    {s t : ℝ} (s0 : 0 ≤ s) (st : s < t) (tT : t ≤ T)
    (hs : x s = 500) (ht : x t = 500) : False := by
  have cn : Continuous (fun r => -x r) := by
    refine Metric.continuous_iff.mpr ?_
    intro b ε he
    obtain ⟨δ,hd,f⟩ := Metric.continuous_iff.mp c b ε he
    refine ⟨δ,hd,?_⟩
    intro a ha
    rw [Real.dist_eq, neg_sub_neg, abs_sub_comm, ← Real.dist_eq]
    exact f a ha
  have keep (a b z : ℝ) (ha : 0 ≤ a) (ab : a ≤ b) (hb : b ≤ T)
      (l : 495 < z) (h : z ≤ 505) (xa : z ≤ x a) : z ≤ x b := by
    have q := wall (fun r => -x r) cn (k := -z) (b := -495) ab
      (neg_le_neg xa) (by linarith) (by
        intro u w au uw wb e
        rcases uw.eq_or_lt with eq|lt
        · rw [eq]
        have q := v u w (ha.trans au) lt (wb.trans hb) (by
          intro r hr
          have d := e r hr
          change -z ≤ -x r ∧ -x r ≤ -495 at d
          constructor <;> linarith)
        exact neg_le_neg q.le)
    exact le_of_neg_le_neg q
  have same : ∀ r ∈ Icc s t, x r = 500 := by
    rintro r ⟨sr,rt⟩
    have a := keep s r 500 s0 sr (rt.trans tT) (by norm_num) (by norm_num) hs.ge
    refine le_antisymm ?_ a
    by_contra! b
    have p := keep r t (min 505 (x r)) (s0.trans sr) rt tT
      (lt_min (by norm_num) (by linarith)) (min_le_left _ _) (min_le_right _ _)
    exact not_le_of_gt (lt_min (show x t < 505 by linarith) (show x t < x r from lt_of_eq_of_lt ht b)) p
  have h := v s t s0 st tT (by
    intro r hr
    rw [same r hr]
    norm_num)
  linarith

def Clock (x : ℝ → ℝ) (T : ℝ) : Prop :=
  (∃! t : ℝ, t ∈ Icc 0 T ∧ x t = 500) ∧
  (∀ t ∈ Icc 0 T, x t = 500 → t - 12.5 ∈ Icc (111.611:ℝ) 275.648) ∧
  (∀ t ∈ Icc 300 T, 800 ≤ x t) ∧
  (∀ t ∈ Icc 360 T, x t ∈ Icc (950:ℝ) 1050)

-- Local electrical obligations for the last row. The early and late barriers
-- need not be attained. T may be any allowed time of the next source edge.
structure Leaf (x : ℝ → ℝ) (T : ℝ) : Prop where
  cont : Continuous x
  start : x 0 ≤ 50
  early : ∀ t ∈ Icc 0 T, t < 124.111 → x t < 500
  late : ∀ t ∈ Icc 288.148 T, 500 < x t
  slope : Band x T
  valid : ∀ t ∈ Icc 300 T, 800 ≤ x t
  rearm : ∀ t ∈ Icc 360 T, x t ∈ Icc (950:ℝ) 1050

theorem clockTree {T : ℝ} (duration : 360 ≤ T)
    (g p : ℕ → ℕ → ℝ → Prop) (x : ℕ → ℝ → ℝ)
    (closed : IsClosed {t | ¬ Rows 10 (fun n i => g n i t)})
    (root : ∀ t ∈ Icc 0 T, ∀ i < count 0, g 0 i t ∧ p 0 i t)
    (step : ∀ t ∈ Icc 0 T, (∀ s ∈ Ico 0 t, Rows 10 (fun n i => g n i s)) →
      ∀ n < 10, ∀ i < count (n+1), p n (parent n i) t → g (n+1) i t ∧ p (n+1) i t)
    (leaf : ∀ i < count 10, p 10 i T → Leaf (x i) T) :
    ∀ i < 19683, Clock (x i) T := by
  intro i hi
  have j : i < count 10 := hi
  have all := compose g p closed root step T ⟨by linarith,le_rfl⟩
  have a := leaf i j (all 10 le_rfl i j).2
  have h := a.late T ⟨by linarith,le_rfl⟩
  obtain ⟨t,ht,e⟩ := intermediate_value_Icc (show 0 ≤ T by linarith) a.cont.continuousOn
    (show (500:ℝ) ∈ Icc (x i 0) (x i T) from ⟨by linarith [a.start],h.le⟩)
  refine ⟨⟨t,⟨ht,e⟩,?_⟩,?_,a.valid,a.rearm⟩
  · rintro u ⟨hu,f⟩
    rcases lt_trichotomy u t with b|b|b
    · exact (unique500 a.cont a.slope hu.1 b ht.2 f e).elim
    · exact b
    · exact (unique500 a.cont a.slope ht.1 b hu.2 e f).elim
  · intro u hu f
    constructor
    · by_contra! b
      linarith [a.early u hu (by linarith)]
    · by_contra! b
      linarith [a.late u ⟨by linarith,hu.2⟩]

theorem restart {z : ℝ} (h : z ∈ Icc (950:ℝ) 1050) :
    1000 - z ∈ Icc (-50:ℝ) 50 := by
  constructor <;> linarith [h.1,h.2]


-- Induction at joins. A node index may range over all positions, including
-- levels 1 through 9. The all-node suffix bound is an electrical premise.
def Ready {ι : Type} (x : ℕ → ι → ℝ → ℝ) (k : ℕ) : Prop :=
  ∀ i, x k i 0 ∈ Icc (-50 : ℝ) 50

theorem repeatClock {ι : Type} (x : ℕ → ι → ℝ → ℝ) (leaf : ℕ → ι)
    (T : ℕ → ℝ) (duration : ∀ k, T k ∈ Icc (360 : ℝ) 500)
    (initial : Ready x 0)
    (join : ∀ k i, x (k+1) i 0 = 1000 - x k i (T k))
    (one : ∀ k, Ready x k →
      (∀ i < 19683, Clock (x k (leaf i)) (T k)) ∧
      (∀ i, ∀ t ∈ Icc 360 (T k), x k i t ∈ Icc (950:ℝ) 1050)) :
    ∀ k, Ready x k ∧ ∀ i < 19683, Clock (x k (leaf i)) (T k) := by
  have ready (k : ℕ) : Ready x k := by
    induction k with
    | zero => exact initial
    | succ k ih =>
      intro i
      rw [join k i]
      exact restart ((one k ih).2 i (T k) ⟨(duration k).1, le_rfl⟩)
  exact fun k => ⟨ready k, (one k (ready k)).1⟩
end Tree
#print axioms Tree.unique500
#print axioms Tree.clockTree
#print axioms Tree.restart
#print axioms Tree.repeatClock
