# PC-90985: Four Alternating Spots Maximize Zero-Dipole Open Magnetic Flux for Every Radius $R > 1$

Complete solution to OpenPhysics Commons problem **PC-90985** (*Do four spots maximize the open magnetic flux of a star with zero dipole?*), proving $M_R = W_R$ and uniqueness of the alternating square for **every** source-surface radius $R > 1$ (closing the full $1 < R < 2$ regime left open by Issue #9614).

## Main Result

For every source-surface radius $R > 1$, the maximum zero-dipole open magnetic flux equals the alternating-square value,
$$M_R = W_R,$$
and the maximizing real signed finite Borel measures on $S^2$ are **precisely the alternating squares**, up to rotation and polarity (`PROOF.md`; `paper.pdf`).

More generally, the same optimality and uniqueness theorem holds for every smooth zonal kernel $K$ on $[-1, 1]$ with $K^{(n)} \ge 0$ for all $n \ge 0$ and $K''(0) > 0$.

## Proof Structure (Parts I–III of `paper.pdf`)

1. **Heat-kernel derivative positivity & convex remainder decomposition (`PROOF.md`, Part I)**:
   - Proves $K^{(n)} \ge 0$ for all $n \ge 0$ and $K''(0) > 0$ for every $R > 1$ via Hadamard factorization and the zonal heat-kernel representation on $S^2$ (§1).
   - Splits $K(t) = L(t) + 2\sum_{n \ge 10\text{ even}} a_n t_+^n$ (§2), where $L$ is strictly convex on $[-1, 1]$ with even part $L_e(t) = a_0 + a_2 t^2 + a_4 t^4 + a_6 t^6 + a_8 t^8$.
   - Applies Carathéodory five-atom reduction + the four certified low-degree chord bounds (`LOW.md`) to $L$ (§3), combines with the positive-part high-power theorem (`HIGH.md`) for all even $n \ge 10$ (§4), and proves uniqueness among arbitrary signed Borel measures without assuming discreteness.
2. **All even positive-part powers $t_+^n$ for $n \ge 10$ (`HIGH.md`, Part II)**:
   - Proves $F_{t_+^n}(P, N) \le W_{t_+^n}$ directly for arbitrary equal-mean probability laws $P, N$ and all even $n \ge 10$ via reweighting, wedge estimates, and an exact tangent bound (rational margin checks verified in `scripts/constants.py`).
3. **Four certified low-degree chord estimates (`LOW.md`, Part III)**:
   - Proves the strict chord inequality `(L1)` for $H_j(t) = (2j+1)t^{2j}$ ($j = 1, 2, 3, 4$) via exact polynomial positivity over $8 \times 10,985 = 87,880$ integer coefficients, independently verified by two separate SymPy scripts (`scripts/low.py` and `scripts/low_projection.py`).

## Verification

```bash
python3 scripts/constants.py
uv run --with numpy --with sympy python3 scripts/low.py
uv run --with sympy python3 scripts/low_projection.py
```

Observed results: `constants.py` verifies exact rational lower margins $4503631/120000000 > 0.03$ and $465631/7500000 > 0.03$; both `low.py` and the independent `low_projection.py` confirm all $87,880$ exact coefficients are nonnegative with only the two expected equality zero indices `[(12, 0, 12), (12, 1, 12)]`.

## Repository Contents

- `paper.pdf` / `paper/main.tex` — Compiled self-contained manuscript (Parts I–III).
- `PROOF.md`, `HIGH.md`, `LOW.md` — Complete proofs for all $R > 1$.
- `scripts/low.py`, `scripts/low_projection.py`, `scripts/constants.py` — Independent exact rational/SymPy verification scripts.
- `audit/PROOF_REVIEW.md`, `audit/LOW_REVIEW.md` — Independent step-by-step audits.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Sanitized derivation and verification trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 manifest.
