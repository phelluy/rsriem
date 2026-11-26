import Lake
open Lake DSL

package «rsriem-lean» where

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git"

/-- Formalisation de la preuve d'existence et d'unicité de la solution
entropique du problème de Riemann de Saint-Venant (voir `stvenant.tex`).

`warningAsError` transforme en erreur tout avertissement, en particulier
`declaration uses 'sorry'` : un `sorry` fait donc échouer `lake build`. -/
@[default_target]
lean_lib StVenant where
  leanOptions := #[⟨`warningAsError, true⟩]
