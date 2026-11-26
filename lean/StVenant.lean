/-
Copyright (c) 2024 rsriem contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.

# Solveur de Riemann de Saint-Venant : existence et unicité de la solution entropique

Ce fichier formalise la preuve, rédigée en langage naturel dans `stvenant.tex`,
de l'existence et de l'unicité de la solution entropique du problème de Riemann
pour les équations de Saint-Venant (eaux peu profondes) à fond plat, **dans le
cas sans apparition du vide**.

Le solveur implémenté dans `src/lib.rs` (fonctions `z`, `k`, `dk`, `riem_sw`)
cherche l'état intermédiaire $(h_*, u_*)$ en résolvant l'équation scalaire
`k h = 0`, où

  `k g ul ur hl hr h = ul - (h - hl) * z g hl h - ur - (h - hr) * z g hr h`

et où `z g a b` est le coefficient de saut (pente de la corde pour une détente,
pente de la corde de Hugoniot pour un choc) :

  `z g a b = 2 * sqrt g / (sqrt a + sqrt b)` si `a > b` (détente),
  `z g a b = sqrt g * sqrt ((a + b) / (2 * a * b))` sinon (choc).

La courbe d'onde est `phi g a h = (h - a) * z g a h` : l'état `(h, u)` est
joignable depuis `(a, u_a)` par une onde admissible du premier champ si et
seulement si `u = u_a - phi g a h`.

Le cas du vide (`crit < 0`, lit sec) est traité par le solveur Rust (les deux
détentes sont poussées jusqu'à `h = 0` et un intervalle de hauteur nulle les
sépare, voir `stvenant.tex` §6.4), mais il n'est **pas** formalisé ici : tous les
énoncés ci-dessous supposent `crit > 0`.

Les énoncés principaux sont :

* `phi_eq_of_le`, `phi_eq_of_ge` : formes fermées de la courbe d'onde ;
* `phi_strictMonoOn` : la courbe d'onde est strictement croissante en `h` ;
* `continuousOn_phi` : la courbe d'onde est continue ;
* `k_strictAntiOn`, `continuousOn_k` : `k` est continue et strictement décroissante ;
* `k_eq_of_le` : pour `h` petit, `k h = crit - 4 * sqrt (g * h)` ;
* `exists_neg_k` : `k` prend des valeurs strictement négatives ;
* `exists_unique_star` : si `crit > 0` (pas de vide), `k` a un unique zéro
  `h_* > 0` ;
* `us1_eq_us2` : les deux formules de `u_*` coïncident ;
* `k_pos_iff` : le signe de `k` localise `h` par rapport à `h_*` ;
* `bisectSeq_length`, `bisectSeq_invariant`, `bisectSeq_tendsto` : la
  dichotomie converge globalement vers `h_*` ;
* `shock_speed_lt_lambda_left`, `shock_speed_lt_ustar` : deux des inégalités
  d'entropie de Lax pour un `1`-choc.

Aucun `sorry` : voir `lakefile.lean`, qui transforme les `sorry` en erreurs.
-/

import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 1000000

noncomputable section

open Set Filter Topology Real

namespace StVenant

/-! ### Définitions, calquées sur le code Rust -/

/-- Coefficient de saut `z(a,b)` du solveur (`src/lib.rs`, fonction `z`).
C'est la pente de la corde `2√g/(√a+√b)` si `a > b` (onde de détente) et la
pente de la corde de Hugoniot `√g √((a+b)/(2ab))` sinon (choc). -/
def z (g a b : ℝ) : ℝ :=
  if a > b then 2 * Real.sqrt g / (Real.sqrt a + Real.sqrt b)
  else Real.sqrt g * Real.sqrt ((a + b) / (2 * a * b))

/-- Courbe d'onde `φ_a(h) = (h - a) z(a, h)`. -/
def phi (g a h : ℝ) : ℝ := (h - a) * z g a h

/-- Fonction scalaire dont le zéro est la hauteur `h_*` de l'état intermédiaire
(`src/lib.rs`, fonction `k`). -/
def k (g ul ur hl hr h : ℝ) : ℝ :=
  ul - (h - hl) * z g hl h - ur - (h - hr) * z g hr h

/-- Critère d'apparition du vide `u_l - u_r + 2√(g h_l) + 2√(g h_r)`. -/
def crit (g ul ur hl hr : ℝ) : ℝ :=
  ul - ur + 2 * Real.sqrt (g * hl) + 2 * Real.sqrt (g * hr)

/-- Branche détente de la courbe d'onde. -/
def phiRare (g a x : ℝ) : ℝ := 2 * Real.sqrt g * (Real.sqrt x - Real.sqrt a)

/-- Branche choc de la courbe d'onde. -/
def phiShock (g a x : ℝ) : ℝ := (x - a) * Real.sqrt (g * ((a + x) / (2 * a * x)))

/-! ### Formes fermées de la courbe d'onde -/

/-- Identité de base : `(√h - √a)(√h + √a) = h - a`. -/
lemma sqrt_sub_mul_sqrt_add {a h : ℝ} (ha : 0 ≤ a) (hh : 0 ≤ h) :
    (Real.sqrt h - Real.sqrt a) * (Real.sqrt h + Real.sqrt a) = h - a := by
  nlinarith [Real.sq_sqrt hh, Real.sq_sqrt ha]

/-- Branche détente : pour `h < a`, `φ_a(h) = 2√g(√h - √a)`. -/
lemma phi_eq_of_lt {g a h : ℝ} (ha : 0 < a) (hh : 0 < h) (hlt : h < a) :
    phi g a h = phiRare g a h := by
  have hkey : (Real.sqrt h - Real.sqrt a) * (Real.sqrt a + Real.sqrt h) = h - a := by
    rw [add_comm (Real.sqrt a)]
    exact sqrt_sub_mul_sqrt_add ha.le hh.le
  simp only [phi, z, phiRare, ite_eq_left hlt]
  conv_lhs => rw [← hkey]
  field_simp

/-- Branche choc : pour `h > a`, `φ_a(h) = (h-a)√(g(a+h)/(2ah))`. -/
lemma phi_eq_of_gt {g a h : ℝ} (hg : 0 ≤ g) (hgt : h > a) :
    phi g a h = phiShock g a h := by
  have hnot : ¬ a > h := not_lt.mpr hgt.le
  simp only [phi, z, phiShock, ite_eq_right hnot]
  rw [mul_assoc, ← Real.sqrt_mul hg]

/-- Formes fermées réunies (lemme 3.1 du document), branche `h ≤ a`. -/
lemma phi_eq_of_le {g a h : ℝ} (ha : 0 < a) (hh : 0 < h) (hle : h ≤ a) :
    phi g a h = phiRare g a h := by
  rcases eq_or_lt_of_le hle with rfl | hlt
  · simp [phi, phiRare]
  · exact phi_eq_of_lt ha hh hlt

/-- Formes fermées réunies (lemme 3.1 du document), branche `h ≥ a`. -/
lemma phi_eq_of_ge {g a h : ℝ} (hg : 0 < g) (hge : a ≤ h) :
    phi g a h = phiShock g a h := by
  rcases eq_or_lt_of_le hge with rfl | hlt
  · simp [phi, phiShock]
  · exact phi_eq_of_gt hg.le hlt

/-! ### Monotonie stricte de la courbe d'onde -/

/-- Cas `h₂ ≤ a` : les deux points sont dans la branche détente. -/
lemma phi_lt_of_le_right {g a h1 h2 : ℝ} (hg : 0 < g) (ha : 0 < a) (hh1 : 0 < h1)
    (h12 : h1 < h2) (h2a : h2 ≤ a) : phi g a h1 < phi g a h2 := by
  have h1a : h1 ≤ a := h12.le.trans h2a
  rw [phi_eq_of_le ha hh1 h1a, phi_eq_of_le ha (hh1.trans h12) h2a]
  simp only [phiRare]
  have hs : Real.sqrt h1 < Real.sqrt h2 := Real.sqrt_lt_sqrt hh1.le h12
  have hg' : 0 < Real.sqrt g := Real.sqrt_pos.2 hg
  nlinarith

/-- Cas mixte `h₁ < a < h₂` : la courbe change de signe en `a`. -/
lemma phi_lt_of_lt_left {g a h1 h2 : ℝ} (hg : 0 < g) (ha : 0 < a) (hh1 : 0 < h1)
    (h1a : h1 < a) (ah2 : a < h2) : phi g a h1 < phi g a h2 := by
  have hh2 : 0 < h2 := ha.trans ah2
  rw [phi_eq_of_le ha hh1 h1a.le, phi_eq_of_ge hg ah2.le]
  simp only [phiRare, phiShock]
  have hs : Real.sqrt h1 < Real.sqrt a := Real.sqrt_lt_sqrt hh1.le h1a
  have hg' : 0 < Real.sqrt g := Real.sqrt_pos.2 hg
  have hpos : 0 < g * ((a + h2) / (2 * a * h2)) := by
    refine mul_pos hg (div_pos (by linarith) (by positivity))
  have hs2 : 0 < Real.sqrt (g * ((a + h2) / (2 * a * h2))) := Real.sqrt_pos.2 hpos
  have hleft : 2 * Real.sqrt g * (Real.sqrt h1 - Real.sqrt a) < 0 := by nlinarith
  have hright : 0 < (h2 - a) * Real.sqrt (g * ((a + h2) / (2 * a * h2))) := by nlinarith
  linarith

/-- `(h-a)√Y = √((h-a)²Y)` pour `h ≥ a`. -/
lemma mul_sqrt_eq_sqrt {g a h : ℝ} (hga : a ≤ h) :
    (h - a) * Real.sqrt (g * ((a + h) / (2 * a * h)))
      = Real.sqrt ((h - a) ^ 2 * (g * ((a + h) / (2 * a * h)))) := by
  rw [Real.sqrt_mul (sq_nonneg (h - a)), Real.sqrt_sq (by linarith)]

/-- Factorisation élémentaire utilisée pour la monotonie dans la branche choc. -/
lemma key_factor (a p q : ℝ) :
    (q - a) ^ 2 * (a + q) * p - (p - a) ^ 2 * (a + p) * q
      = (q - p) * (p * q * (p + q) - a * p * q - a ^ 3) := by
  ring

/-- Cas `a ≤ h₁` : les deux points sont dans la branche choc. -/
lemma phi_lt_of_ge_left {g a h1 h2 : ℝ} (hg : 0 < g) (ha : 0 < a) (hh1 : 0 < h1)
    (h1a : a ≤ h1) (h12 : h1 < h2) : phi g a h1 < phi g a h2 := by
  have hh2 : 0 < h2 := hh1.trans h12
  have h2a : a ≤ h2 := h1a.trans h12.le
  rw [phi_eq_of_ge hg h1a, phi_eq_of_ge hg h2a]
  simp only [phiShock]
  rw [mul_sqrt_eq_sqrt h1a, mul_sqrt_eq_sqrt h2a]
  refine Real.sqrt_lt_sqrt (by positivity) ?_
  have hpoly : (h1 - a) ^ 2 * (a + h1) * h2 < (h2 - a) ^ 2 * (a + h2) * h1 := by
    have hfac := key_factor a h1 h2
    have hqp : 0 < h2 - h1 := by linarith
    have hstep1 : h1 * h2 * h2 ≤ h1 * h2 * (h1 + h2 - a) := by
      refine mul_le_mul_of_nonneg_left ?_ (by positivity)
      linarith
    have hstep2 : h1 ^ 3 < h1 * h2 * h2 := by
      have hp : 0 < h1 * (h2 - h1) * (h2 + h1) := by
        refine mul_pos (mul_pos hh1 hqp) ?_
        linarith
      nlinarith [hp]
    have hstep3 : a ^ 3 ≤ h1 ^ 3 := pow_le_pow_left₀ ha.le h1a 3
    have hfinal : 0 < h1 * h2 * (h1 + h2) - a * h1 * h2 - a ^ 3 := by
      have he : h1 * h2 * (h1 + h2) - a * h1 * h2 - a ^ 3
          = h1 * h2 * (h1 + h2 - a) - a ^ 3 := by ring
      rw [he]
      linarith
    have hprod : 0 < (h2 - h1) * (h1 * h2 * (h1 + h2) - a * h1 * h2 - a ^ 3) :=
      mul_pos hqp hfinal
    linarith [hfac, hprod]
  have hdiv : (h1 - a) ^ 2 * (a + h1) / (a * h1) < (h2 - a) ^ 2 * (a + h2) / (a * h2) := by
    rw [div_lt_div_iff₀ (by positivity) (by positivity)]
    nlinarith [hpoly]
  have e1 : (h1 - a) ^ 2 * (g * ((a + h1) / (2 * a * h1)))
      = (g / 2) * ((h1 - a) ^ 2 * (a + h1) / (a * h1)) := by ring_nf
  have e2 : (h2 - a) ^ 2 * (g * ((a + h2) / (2 * a * h2)))
      = (g / 2) * ((h2 - a) ^ 2 * (a + h2) / (a * h2)) := by ring_nf
  rw [e1, e2]
  nlinarith [hdiv, hg]

/-- Lemme 3.3 du document : la courbe d'onde est strictement croissante. -/
theorem phi_strictMonoOn {g a : ℝ} (hg : 0 < g) (ha : 0 < a) :
    StrictMonoOn (phi g a) (Ioi 0) := by
  intro h1 hh1 h2 hh2 h12
  rcases le_or_gt h2 a with h2a | ha2
  · exact phi_lt_of_le_right hg ha hh1 h12 h2a
  rcases le_or_gt a h1 with ha1 | h1a
  · exact phi_lt_of_ge_left hg ha hh1 ha1 h12
  · exact phi_lt_of_lt_left hg ha hh1 h1a ha2

/-! ### Continuité de la courbe d'onde -/

lemma continuous_phiRare (g a : ℝ) : Continuous (phiRare g a) := by
  have h : Continuous fun x : ℝ => 2 * Real.sqrt g * (Real.sqrt x - Real.sqrt a) := by
    fun_prop
  exact h

lemma continuousOn_phiShock {g a : ℝ} (ha : 0 < a) :
    ContinuousOn (phiShock g a) (Ioi 0) := by
  have hinner : ContinuousOn (fun x : ℝ => g * ((a + x) / (2 * a * x))) (Ioi 0) := by
    refine ContinuousOn.mul continuousOn_const ?_
    refine ContinuousOn.div ?_ ?_ ?_
    · exact continuousOn_const.add continuousOn_id
    · exact (continuousOn_const.mul continuousOn_id : ContinuousOn (fun x : ℝ => 2 * a * x) (Ioi 0))
    · intro x hx
      have hx0 : 0 < x := hx
      have hpos : 0 < 2 * a * x := by positivity
      exact hpos.ne'
  refine ContinuousOn.mul ?_ ?_
  · exact (continuousOn_id.sub continuousOn_const : ContinuousOn (fun x : ℝ => x - a) (Ioi 0))
  · exact ContinuousOn.sqrt hinner

/-- La courbe d'onde est continue, en dépit de la définition par morceaux de `z`. -/
theorem continuousOn_phi {g a : ℝ} (hg : 0 < g) (ha : 0 < a) :
    ContinuousOn (phi g a) (Ioi 0) := by
  have hcont : ContinuousOn (fun x : ℝ => if a > x then phiRare g a x else phiShock g a x)
      (Ioi 0) := by
    refine ContinuousOn.if ?_ ?_ ?_
    · intro x hx
      have hx' : x = a := by
        have hset : {y : ℝ | a > y} = Iio a := rfl
        have h1 : x ∈ frontier (Iio a) := by rw [← hset]; exact hx.2
        rw [frontier_Iio] at h1
        simpa using h1
      subst hx'
      simp [phiRare, phiShock]
    · exact (continuous_phiRare g a).continuousOn.mono inter_subset_left
    · exact (continuousOn_phiShock ha).mono inter_subset_left
  refine hcont.congr ?_
  intro x hx
  simp only []
  by_cases hxa : a > x
  · rw [ite_eq_left hxa]
    exact phi_eq_of_le ha hx hxa.le
  · rw [ite_eq_right hxa]
    exact phi_eq_of_ge hg (le_of_not_gt hxa)

/-! ### La fonction `k` -/

lemma k_eq (g ul ur hl hr h : ℝ) :
    k g ul ur hl hr h = ul - phi g hl h - ur - phi g hr h := rfl

/-- Lemme 4.1 du document : `k` est strictement décroissante. -/
theorem k_strictAntiOn {g ul ur hl hr : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr) :
    StrictAntiOn (k g ul ur hl hr) (Ioi 0) := by
  intro h1 hh1 h2 hh2 h12
  rw [k_eq, k_eq]
  have h1' := phi_strictMonoOn hg hgl hh1 hh2 h12
  have h2' := phi_strictMonoOn hg hgr hh1 hh2 h12
  linarith

theorem continuousOn_k {g ul ur hl hr : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr) :
    ContinuousOn (k g ul ur hl hr) (Ioi 0) := by
  have h1 := continuousOn_phi hg hgl
  have h2 := continuousOn_phi hg hgr
  have hfun : k g ul ur hl hr = fun h => ul - phi g hl h - ur - phi g hr h := by
    funext h
    exact k_eq g ul ur hl hr h
  rw [hfun]
  exact (((continuousOn_const (s := Ioi (0 : ℝ)) (c := ul)).sub h1).sub continuousOn_const).sub h2

/-- Lemme 4.2 du document : pour `h` petit, `k h = crit - 4√(gh)`. -/
lemma k_eq_of_le {g ul ur hl hr h : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr)
    (hpos : 0 < h) (hle : h ≤ hl) (hle' : h ≤ hr) :
    k g ul ur hl hr h = crit g ul ur hl hr - 4 * Real.sqrt (g * h) := by
  rw [k_eq, phi_eq_of_le hgl hpos hle, phi_eq_of_le hgr hpos hle']
  simp only [phiRare, crit]
  have e1 : Real.sqrt g * Real.sqrt hl = Real.sqrt (g * hl) := (Real.sqrt_mul hg.le hl).symm
  have e2 : Real.sqrt g * Real.sqrt hr = Real.sqrt (g * hr) := (Real.sqrt_mul hg.le hr).symm
  have e3 : Real.sqrt g * Real.sqrt h = Real.sqrt (g * h) := (Real.sqrt_mul hg.le h).symm
  nlinarith [e1, e2, e3]

/-- Encadrement inférieur : si `crit > 0`, `k` est strictement positive quelque
part (lemme 4.2 du document). -/
lemma exists_pos_k {g ul ur hl hr : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr)
    (hcrit : 0 < crit g ul ur hl hr) :
    ∃ h0, 0 < h0 ∧ h0 ≤ hl ∧ h0 ≤ hr ∧ 0 < k g ul ur hl hr h0 := by
  set c := crit g ul ur hl hr with hc
  set h0 := min (c ^ 2 / (64 * g)) (min hl hr / 2) with hh0
  have hminpos : 0 < min hl hr := lt_min hgl hgr
  have h0pos : 0 < h0 := lt_min (by positivity) (by positivity)
  have h0le1 : h0 ≤ hl := by
    have hm : min hl hr / 2 ≤ hl := by
      have := min_le_left hl hr
      linarith
    exact (min_le_right _ _).trans hm
  have h0le2 : h0 ≤ hr := by
    have hm : min hl hr / 2 ≤ hr := by
      have := min_le_right hl hr
      linarith
    exact (min_le_right _ _).trans hm
  refine ⟨h0, h0pos, h0le1, h0le2, ?_⟩
  rw [k_eq_of_le hg hgl hgr h0pos h0le1 h0le2]
  have hgh0 : g * h0 ≤ c ^ 2 / 64 := by
    have hle : h0 ≤ c ^ 2 / (64 * g) := min_le_left _ _
    have hmul : g * h0 ≤ g * (c ^ 2 / (64 * g)) := mul_le_mul_of_nonneg_left hle hg.le
    have heq : g * (c ^ 2 / (64 * g)) = c ^ 2 / 64 := by
      field_simp
    linarith [hmul, heq]
  have hsqrt : Real.sqrt (g * h0) ≤ c / 8 := by
    have h8 : Real.sqrt (c ^ 2 / 64) = c / 8 := by
      rw [show c ^ 2 / 64 = (c / 8) ^ 2 by ring, Real.sqrt_sq (by positivity)]
    calc Real.sqrt (g * h0) ≤ Real.sqrt (c ^ 2 / 64) := Real.sqrt_le_sqrt hgh0
      _ = c / 8 := h8
  linarith

/-- Encadrement supérieur : `k` prend des valeurs strictement négatives (lemme 4.3). -/
lemma exists_neg_k {g ul ur hl hr : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr) :
    ∃ H, 0 < H ∧ hl ≤ H ∧ hr ≤ H ∧ k g ul ur hl hr H < 0 := by
  set c1 := Real.sqrt (g / (2 * hl)) with hc1
  set c2 := Real.sqrt (g / (2 * hr)) with hc2
  have hc1pos : 0 < c1 := Real.sqrt_pos.2 (by positivity)
  have hc2pos : 0 < c2 := Real.sqrt_pos.2 (by positivity)
  have hcsum : 0 < c1 + c2 := by linarith
  set H := (|ul - ur| + hl * c1 + hr * c2) / (c1 + c2) + hl + hr + 1 with hH
  have hHpos : 0 < H := by
    have : 0 ≤ (|ul - ur| + hl * c1 + hr * c2) / (c1 + c2) := by positivity
    linarith
  have hHle1 : hl ≤ H := by
    have : 0 ≤ (|ul - ur| + hl * c1 + hr * c2) / (c1 + c2) := by positivity
    linarith
  have hHle2 : hr ≤ H := by
    have : 0 ≤ (|ul - ur| + hl * c1 + hr * c2) / (c1 + c2) := by positivity
    linarith
  refine ⟨H, hHpos, hHle1, hHle2, ?_⟩
  -- minoration des deux courbes d'onde
  have key : ∀ a : ℝ, 0 < a → a ≤ H → (H - a) * Real.sqrt (g / (2 * a)) ≤ phi g a H := by
    intro a ha haH
    rw [phi_eq_of_ge hg haH, phiShock]
    refine mul_le_mul_of_nonneg_left ?_ (by linarith)
    refine Real.sqrt_le_sqrt ?_
    have h1 : (1 : ℝ) / (2 * a) ≤ (a + H) / (2 * a * H) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith
    calc g / (2 * a) = g * (1 / (2 * a)) := by ring
      _ ≤ g * ((a + H) / (2 * a * H)) := by nlinarith [h1, hg]
  have hb1 : (H - hl) * c1 ≤ phi g hl H := by
    have := key hl hgl hHle1
    rwa [hc1]
  have hb2 : (H - hr) * c2 ≤ phi g hr H := by
    have := key hr hgr hHle2
    rwa [hc2]
  have hHc : H * (c1 + c2) = (|ul - ur| + hl * c1 + hr * c2) + (hl + hr + 1) * (c1 + c2) := by
    rw [hH]
    field_simp
    ring
  have hHbound : (ul - ur) + (hl * c1 + hr * c2) < H * (c1 + c2) := by
    rw [hHc]
    have habs : ul - ur ≤ |ul - ur| := le_abs_self _
    have hpos : 0 < (hl + hr + 1) * (c1 + c2) := by positivity
    nlinarith
  rw [k_eq]
  nlinarith [hb1, hb2]

/-- Théorème 4.4 du document : existence et unicité de la hauteur `h_*` de
l'état intermédiaire, dans le cas sans apparition du vide. -/
theorem exists_unique_star {g ul ur hl hr : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr)
    (hcrit : 0 < crit g ul ur hl hr) :
    ∃! hstar : ℝ, 0 < hstar ∧ k g ul ur hl hr hstar = 0 := by
  obtain ⟨h0, h0pos, h0le1, h0le2, hk0⟩ := exists_pos_k hg hgl hgr hcrit
  obtain ⟨H, Hpos, Hle1, Hle2, hkH⟩ := exists_neg_k (ul := ul) (ur := ur) hg hgl hgr
  have hle : h0 ≤ H := h0le1.trans Hle1
  have hcont : ContinuousOn (k g ul ur hl hr) (Icc h0 H) :=
    (continuousOn_k hg hgl hgr).mono (fun x hx => lt_of_lt_of_le h0pos hx.1)
  have hmem : (0 : ℝ) ∈ Icc (k g ul ur hl hr H) (k g ul ur hl hr h0) :=
    ⟨le_of_lt hkH, le_of_lt hk0⟩
  obtain ⟨x, hxI, hxk⟩ := intermediate_value_Icc' hle hcont hmem
  refine ⟨x, ⟨lt_of_lt_of_le h0pos hxI.1, hxk⟩, ?_⟩
  rintro y ⟨hypos, hyk⟩
  have hinj := (k_strictAntiOn (ul := ul) (ur := ur) hg hgl hgr).injOn
  exact (hinj (mem_Ioi.2 (lt_of_lt_of_le h0pos hxI.1)) (mem_Ioi.2 hypos)
    (by rw [hxk, hyk])).symm

/-- Théorème 4.4 du document, forme utilisable : les deux formules du code
(`us1` et `us2`) pour la vitesse intermédiaire coïncident. -/
theorem us1_eq_us2 {g ul ur hl hr hstar : ℝ} (hk : k g ul ur hl hr hstar = 0) :
    ul - phi g hl hstar = ur + phi g hr hstar := by
  rw [k_eq] at hk
  linarith

/-! ### Signe de `k` et convergence de l'algorithme

Le code Rust résout `k h = 0` par une itération de Newton. La preuve
d'existence du théorème `exists_unique_star` n'utilise que la continuité et la
monotonie de `k` : elle vaut donc pour n'importe quelle méthode de recherche de
zéro convergente. On formalise ici la dichotomie, dont la convergence est
globale dès que l'on dispose d'un encadrement initial (ce que fournissent
`exists_pos_k` et `exists_neg_k`).
-/

/-- Le signe de `k` localise `h` par rapport à la hauteur `h_*`. -/
theorem k_pos_iff {g ul ur hl hr hstar h : ℝ} (hg : 0 < g) (hgl : 0 < hl) (hgr : 0 < hr)
    (hh : 0 < h) (hs : 0 < hstar) (hk : k g ul ur hl hr hstar = 0) :
    0 < k g ul ur hl hr h ↔ h < hstar := by
  have hdec := k_strictAntiOn (ul := ul) (ur := ur) hg hgl hgr
  constructor
  · intro hpos
    rcases lt_trichotomy h hstar with hlt | heq | hgt
    · exact hlt
    · rw [heq] at hpos
      linarith
    · have hlt2 := hdec (mem_Ioi.2 hs) (mem_Ioi.2 hh) hgt
      linarith
  · intro hlt
    have hlt2 := hdec (mem_Ioi.2 hh) (mem_Ioi.2 hs) hlt
    linarith

/-- Un pas de dichotomie sur `kk`, à partir de l'encadrement `(α, β)` tel que
`kk α ≥ 0 ≥ kk β`. -/
def bisectStep (kk : ℝ → ℝ) (α β : ℝ) : ℝ × ℝ :=
  if 0 ≤ kk ((α + β) / 2) then ((α + β) / 2, β) else (α, (α + β) / 2)

/-- Suite des encadrements produits par la dichotomie. -/
def bisectSeq (kk : ℝ → ℝ) (α β : ℝ) : ℕ → ℝ × ℝ
  | 0 => (α, β)
  | n + 1 => bisectStep kk (bisectSeq kk α β n).1 (bisectSeq kk α β n).2

/-- La longueur de l'encadrement est divisée par deux à chaque étape. -/
lemma bisectSeq_length (kk : ℝ → ℝ) (α β : ℝ) :
    ∀ n : ℕ, (bisectSeq kk α β n).2 - (bisectSeq kk α β n).1 = (β - α) / 2 ^ n := by
  intro n
  induction n with
  | zero => simp [bisectSeq]
  | succ m ih =>
    show (bisectStep kk (bisectSeq kk α β m).1 (bisectSeq kk α β m).2).2
        - (bisectStep kk (bisectSeq kk α β m).1 (bisectSeq kk α β m).2).1 = (β - α) / 2 ^ (m + 1)
    rw [bisectStep]
    split_ifs with h
    · have h1 : (bisectSeq kk α β m).2 - ((bisectSeq kk α β m).1 + (bisectSeq kk α β m).2) / 2
          = ((bisectSeq kk α β m).2 - (bisectSeq kk α β m).1) / 2 := by ring
      simp only [h1, ih, pow_succ]
      ring
    · have h1 : ((bisectSeq kk α β m).1 + (bisectSeq kk α β m).2) / 2 - (bisectSeq kk α β m).1
          = ((bisectSeq kk α β m).2 - (bisectSeq kk α β m).1) / 2 := by ring
      simp only [h1, ih, pow_succ]
      ring

/-- Les extrémités de l'encadrement restent dans l'encadrement initial et
encadrent toujours un zéro de `kk` (invariant de la dichotomie). -/
lemma bisectSeq_invariant {kk : ℝ → ℝ} {α β : ℝ} (hαβ : α ≤ β)
    (hα : 0 ≤ kk α) (hβ : kk β ≤ 0) :
    ∀ n : ℕ, α ≤ (bisectSeq kk α β n).1 ∧ (bisectSeq kk α β n).1 ≤ (bisectSeq kk α β n).2
      ∧ (bisectSeq kk α β n).2 ≤ β ∧ 0 ≤ kk (bisectSeq kk α β n).1
      ∧ kk (bisectSeq kk α β n).2 ≤ 0 := by
  intro n
  induction n with
  | zero => simp [bisectSeq, hαβ, hα, hβ]
  | succ m ih =>
    obtain ⟨h1, h2, h3, h4, h5⟩ := ih
    rw [bisectSeq, bisectStep]
    split_ifs with h
    · simp only
      exact ⟨le_trans h1 (by linarith), by linarith, h3, h, by linarith⟩
    · push Not at h
      simp only
      exact ⟨h1, by linarith, le_trans (by linarith) h3, h4, le_of_lt h⟩

/-- La suite des extrémités gauches converge vers le zéro `h_*` de `kk`
(convergence globale de la dichotomie). -/
theorem bisectSeq_tendsto {kk : ℝ → ℝ} {α β hstar : ℝ} (hαβ : α ≤ β)
    (hα : 0 ≤ kk α) (hβ : kk β ≤ 0) (hcont : ContinuousOn kk (Icc α β))
    (hmono : ∀ x, α ≤ x → x ≤ β → ∀ y, α ≤ y → y ≤ β → x ≤ y → kk y ≤ kk x)
    (hhstar : kk hstar = 0) (huniq : ∀ x, α ≤ x → x ≤ β → kk x = 0 → x = hstar) :
    Tendsto (fun n : ℕ => (bisectSeq kk α β n).1) atTop (𝓝 hstar) := by
  have hmono' : ∀ x y : ℝ, α ≤ x → x ≤ y → y ≤ β → kk y ≤ kk x := by
    intro x y hx hxy hy
    exact hmono x hx (hxy.trans hy) y (hx.trans hxy) hy hxy
  -- la racine est dans l'intervalle initial (théorème des valeurs intermédiaires)
  have hmem : hstar ∈ Icc α β := by
    have hsub := intermediate_value_Icc' hαβ hcont
    have h0 : (0 : ℝ) ∈ Icc (kk β) (kk α) := ⟨hβ, hα⟩
    obtain ⟨y, hy, hyk⟩ := hsub h0
    rw [← huniq y hy.1 hy.2 hyk]
    exact hy
  -- la racine reste dans l'encadrement
  have hroot : ∀ n : ℕ, (bisectSeq kk α β n).1 ≤ hstar ∧ hstar ≤ (bisectSeq kk α β n).2 := by
    intro n
    obtain ⟨h1, h2, h3, h4, h5⟩ := bisectSeq_invariant hαβ hα hβ n
    constructor
    · by_contra hcon
      push Not at hcon
      have hle : kk (bisectSeq kk α β n).1 ≤ kk hstar :=
        hmono' hstar _ hmem.1 hcon.le (by linarith)
      rw [hhstar] at hle
      have hzero : kk (bisectSeq kk α β n).1 = 0 := le_antisymm hle h4
      have heq := huniq _ h1 (by linarith) hzero
      linarith
    · by_contra hcon
      push Not at hcon
      have hle : kk hstar ≤ kk (bisectSeq kk α β n).2 :=
        hmono' _ hstar (by linarith) hcon.le hmem.2
      rw [hhstar] at hle
      have hzero : kk (bisectSeq kk α β n).2 = 0 := le_antisymm h5 hle
      have heq := huniq _ (by linarith) h3 hzero
      linarith
  -- encadrement de l'erreur
  have herr : ∀ n : ℕ, |(bisectSeq kk α β n).1 - hstar| ≤ (β - α) / 2 ^ n := by
    intro n
    obtain ⟨r1, r2⟩ := hroot n
    rw [abs_sub_comm, abs_of_nonneg (by linarith : 0 ≤ hstar - (bisectSeq kk α β n).1)]
    have hlen := bisectSeq_length kk α β n
    linarith
  -- la majoration tend vers 0
  have hlim : Tendsto (fun n : ℕ => (β - α) / 2 ^ n) atTop (𝓝 0) := by
    have hgeom : Tendsto (fun n : ℕ => ((1 : ℝ) / 2) ^ n) atTop (𝓝 0) :=
      tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
    have := hgeom.const_mul (β - α)
    simpa [div_eq_mul_inv, inv_pow] using this
  have hzero : Tendsto (fun n : ℕ => |(bisectSeq kk α β n).1 - hstar|) atTop (𝓝 0) :=
    squeeze_zero (fun n => abs_nonneg _) herr hlim
  rw [tendsto_iff_norm_sub_tendsto_zero]
  simpa [Real.norm_eq_abs] using hzero

/-! ### Conditions d'entropie de Lax (cas d'un 1-choc)

Si `h_l < h_*`, la première onde est un choc de vitesse
`σ₁ = u_l - √(g h_* (h_* + h_l) / (2 h_l))`. On vérifie les deux inégalités
`σ₁ < λ₁(W_L)` et `σ₁ < u_*`.
-/

/-- `σ₁ < λ₁(W_L)` : le choc est compressif du côté gauche. -/
theorem shock_speed_lt_lambda_left {g hl hs : ℝ} (hg : 0 < g) (hhl : 0 < hl) (hhs : hl < hs) :
    Real.sqrt (g * hl) < Real.sqrt (g * hs * (hs + hl) / (2 * hl)) := by
  have hhs0 : 0 < hs := hhl.trans hhs
  refine Real.sqrt_lt_sqrt (by positivity) ?_
  rw [lt_div_iff₀ (by positivity : (0 : ℝ) < 2 * hl)]
  nlinarith [mul_pos hhl hhl, mul_pos hhl hhs0, mul_pos hg hhl, mul_pos hg hhs0]

/-- `σ₁ < u_*` : le choc se propage moins vite que l'état intermédiaire. -/
theorem shock_speed_lt_ustar {g hl hs : ℝ} (hg : 0 < g) (hhl : 0 < hl) (hhs : hl < hs) :
    (hs - hl) * Real.sqrt (g * (hs + hl) / (2 * hl * hs))
      < Real.sqrt (g * hs * (hs + hl) / (2 * hl)) := by
  have hhs0 : 0 < hs := hhl.trans hhs
  have hpos1 : 0 < g * (hs + hl) / (2 * hl * hs) := by positivity
  have hpos2 : 0 < g * hs * (hs + hl) / (2 * hl) := by positivity
  have hsq : Real.sqrt (g * hs * (hs + hl) / (2 * hl))
      = hs * Real.sqrt (g * (hs + hl) / (2 * hl * hs)) := by
    have h1 : (Real.sqrt (g * hs * (hs + hl) / (2 * hl))) ^ 2
        = g * hs * (hs + hl) / (2 * hl) := Real.sq_sqrt hpos2.le
    have h2 : (hs * Real.sqrt (g * (hs + hl) / (2 * hl * hs))) ^ 2
        = g * hs * (hs + hl) / (2 * hl) := by
      rw [mul_pow, Real.sq_sqrt hpos1.le]
      field_simp
    have hnn1 : 0 ≤ Real.sqrt (g * hs * (hs + hl) / (2 * hl)) := Real.sqrt_nonneg _
    have hnn2 : 0 ≤ hs * Real.sqrt (g * (hs + hl) / (2 * hl * hs)) := by positivity
    nlinarith [h1, h2, hnn1, hnn2]
  rw [hsq]
  have : 0 < Real.sqrt (g * (hs + hl) / (2 * hl * hs)) := Real.sqrt_pos.2 hpos1
  nlinarith

/-! ### Vérification : aucune hypothèse supplémentaire

Les théorèmes ci-dessous ne dépendent que des axiomes standard de Lean 4
(`propext`, `Classical.choice`, `Quot.sound`) : aucune `sorry`, aucun axiome
ajouté. -/

#print axioms StVenant.exists_unique_star
#print axioms StVenant.phi_strictMonoOn
#print axioms StVenant.continuousOn_k
#print axioms StVenant.k_eq_of_le
#print axioms StVenant.bisectSeq_tendsto
#print axioms StVenant.k_pos_iff
#print axioms StVenant.shock_speed_lt_ustar


end StVenant
