# AI Derivation and Verification Trajectory (PC-90985)

- **Problem**: OpenPhysics Commons PC-90985 (*Do four spots maximize the open magnetic flux of a star with zero dipole?*)
- **AI models and settings**: GPT-6 series
- **Sanitized trace**: `trace/session_trace.jsonl` (39 events, `2026-12-27T11:40:54.435Z` to `2026-12-27T12:07:48.290Z`)

## Workflow Summary

1. **Convex remainder + positive-part power split (`PROOF.md`)**: Used Hadamard factorization and zonal heat-kernel positivity to show $K^{(n)} \ge 0$ for all $R > 1$, then split $K(t) = L(t) + 2\sum_{n \ge 10\text{ even}} a_n t_+^n$ keeping $L$ strictly convex on $[-1, 1]$.
2. **All high even powers $t_+^n$ (`HIGH.md`)**: Proved the alternating-square bound directly for all $n \ge 10$ via reweighting, wedge estimates, and exact tangent bounds verified rationally in `scripts/constants.py`.
3. **Low-degree chord certificates (`LOW.md`)**: Certified the four low even powers ($j = 1, 2, 3, 4$) across $87,880$ exact nonnegative integer coefficients (`scripts/low.py`), independently re-derived and verified from scratch in `scripts/low_projection.py` (`audit/LOW_REVIEW.md`, `audit/PROOF_REVIEW.md`).
