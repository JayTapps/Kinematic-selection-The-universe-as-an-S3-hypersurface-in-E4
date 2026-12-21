/-
Root module for audited KS definitions (`KS/Defs/*.lean`).

Per `LEAN_PLAN.md`, each definition file added here includes concrete sanity examples
(e.g., round sphere, diagonal shape operator) and undergoes two-person statement audit.
Draft definition modules (`KS/Defs/MA*.lean`) are elaborated via `Challenge.lean` (`lake build Challenge`)
until audited (`C-03`) and paired with proved targets, keeping `leanchecker`/`lake check` within
GitHub runner memory limits.
-/
