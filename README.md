# PC-620: Stability of Two-Component Unitary Fermi Gases Near Equal Masses

Complete affirmative resolution of **PC-620** ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000620)): there exists a universal mass-ratio threshold $0 < m_0 < 1$, independent of the particle numbers $N, M \ge 1$ and the spectral parameter $\mu > 0$, such that the Finco–Teta / Ter-Martirosyan–Skornyakov unitary quadratic form satisfies $T_\mu(\xi) \ge 0$ and $F_0(\psi) \ge 0$ for every mass ratio $m \in [m_0, 1/m_0]$ and all integers $N, M \ge 1$.

## Scope and Method Summary

- **Exact Cutoff Identity (`PROOF.md` §2):** Working on the tensor product of the two fermionic exterior algebras with normalized creation/annihilation operators, the cutoff equal-mass deficit decomposes as a sum of four squares (error norms plus spectator vacancy norms), while the kinetic imbalance $K_A - K_B$ is isolated cleanly before perturbing the mass ratio.
- **Vacancy-Projection Transfer & Pair-Position Half-Derivative (`PROOF.md` §3–§4):** Two linearly independent smooth test profiles with orthogonalized creation orbitals transfer the spectator-vacancy estimate across both ordering conventions without paying any fraction of the linearly divergent contact counterterm. Averaging over displacements and dyadic annulus inversion extends the bound to arbitrary smooth spectator test orbitals with constants independent of $N, M$, and the UV cutoff $\Lambda$.
- **Uniform Mass-Imbalance Bound & Contact Limit (`PROOF.md` §5–§7):** Cancellation of scalar contractions at opposite momenta yields $|K_A - K_B| \le C \cdot E_1$ for a single universal constant $C \ge 1$, giving the explicit reciprocal interval $[m_0, 1/m_0]$ with $m_0 = (2C - 1)/(2C + 1) \in (0, 1)$. Taking the smooth cutoff $\Lambda \to ∞$ recovers $T_\mu(\xi) \ge 0$ with the exact diagonal factor $2\pi^2 [m/(m+1)]^{3/2}$ and all three exchange terms $(N-1)\varphi_1$, $(M-1)\varphi_2$, $(N-1)(M-1)\varphi_3$ (including empty-spectator cases $N=1$ or $M=1$), and density extends positivity to the full $H^{1/2}$ charge domain and physical form $F_0(\psi) \ge 0$.
- **Explicit Scope Boundaries:** This work establishes existence of a universal reciprocal stability interval $[m_0, 1/m_0]$ for the exact posted quadratic forms $T_\mu$ and $F_0$. It does not optimize the numerical value of $m_0$, nor does it address form closedness, self-adjointness, or the thermodynamic limit.

## Verification Artifacts

| File | Role |
|---|---|
| `PROOF.md` | Complete self-contained mathematical proof (§1–§7) |
| `PC0620.lean` | Lean 4.35.0 / Mathlib formalization of 5 core algebraic & interval theorems in `ContactForm` (`pass_two`, `transfer`, `joint_vacancy`, `relative_energy`, `reciprocal_interval`); compiles with `-DwarningAsError=true` and only standard axioms (`propext`, `Classical.choice`, `Quot.sound`) |
| `verify_pc0620.py` | Self-contained offline Python script (standard library only) checking exact exterior-algebra identities on 3 orbitals per species (64 basis states), two-position and joint-vacancy identities, exact signed Gram expansions across all 9 sectors $(N,M) \in \{1,2,3\}^2$, and rational kernel / mass-ratio identities |
| `check_lean.sh` | Reproducible Lean 4.35.0 verification entrypoint |
| `outputs/verification_output.txt` | Captured verification outputs from Lean 4.35.0 and `verify_pc0620.py` |
| `trace/session_trace.jsonl` | Redacted 64-event sanitized chronological UTC session trajectory |
| `AI_TRAJECTORY.md` | Overview of the AI-assisted derivation and independent verification workflow |
| `SHA256SUMS.txt` | Cryptographic checksums of all package files |

> **Formalization scope note:** Although `PC-620` is tagged `has_checker: true` in the index, `PC0620.lean` formalizes five core supporting operator/transport/interval lemmas rather than a `Challenge.lean`/`Solution.lean` comparator against the full continuum quadratic form. The complete continuum functional-analytic proof resides in `PROOF.md`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc0620.py
shasum -a 256 -c SHA256SUMS.txt
```

## License

Code is released under Apache-2.0 (`LICENSE`); mathematical text and data are made available under CC BY 4.0.
