# PC-90435 — Exact Equality $H = U_*$ for the Hovering Magnetic Top

Complete computer-assisted proof resolving **PC-90435** (proposal [#3551](https://github.com/OpenRSI-Foundation/physics-commons/issues/3551)): in the adiabatic, prescribed-magnetization translation model with no common size bound, one field comparison per curvature ratio is exact,

$$8.93279562 < H = U_* < 8.93279572.$$

## Contents

- `PROOF.md`: Complete proof covering moment kernels, certified stationary aligned profile, global upper bound $U_* \le G_*$ (both outside $(2.36, 2.40)$ and in the local contact neighborhood), global axis maximum drop check (near-plane, intermediate axis, and far-field), strict comparison and finite-base approximation ($H \ge G_*$), interval quadrature, and Krawczyk/contraction certification.
- `interval.hpp`, `kernels.hpp`, `quadrature.hpp`: Self-contained C++20 IEEE binary64 outward-rounded interval arithmetic, dipole kernels, and adaptive 2-node Gauss-Hermite / direct range quadrature.
- `root.cpp`, `outside.cpp`, `local.cpp`, `field.cpp`, `axis.cpp`, `central.cpp`: Certified interval verification programs.
- `verify.sh`, `REPLAY.sh`: Build and replay scripts (`bash verify.sh build` runs all four C++20 interval provers; `python3 audit_particles.py` runs independent SymPy + `python-flint` Arb cross-checks).
- `verified/{root,outside,local,field}.log`, `AUDIT_PARTICLES.md`, `audit_particles.log`: Saved verification outputs and independent symbolic/Arb audit report.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl`: Sanitized chronological UTC working trace (101 events across 4 sessions).
- `SHA256SUMS.txt`: SHA-256 integrity manifest for all repository files.

## Reproduction

```sh
bash verify.sh build
python3 -I -B audit_particles.py
shasum -a 256 -c SHA256SUMS.txt
```
