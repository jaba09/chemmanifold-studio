# D6: physics-only ARC22 reaction-step pairs for methane/air chemistry surrogates

Training data of the paper "The most accurate chemistry network is not the one that holds the flame"
(paper 10). Produced by the coverage-driven exploration loop (COVLOOP).

## What is in it

| File | Content |
|---|---|
| `general/pairs.npz` | General sampling, 15 canonical families, 1.10 M pairs (not part of D6's training pairs; mixing partners of the seeded rounds) |
| `general/segments.npz` | 4000 reference segments of 24 steps (rollout loss) |
| `iter1/pairs_seeded.npz` | Round 1, seeded from ARC22 reference solutions of both flows (74,502 pairs) |
| `iter2/pairs_seeded.npz` | Round 2, same seeding (179,168 pairs) |
| `iter3/pairs_seeded.npz`, `iter4/pairs_seeded.npz` | Rounds 3-4, seeded from surrogate states in Case B (1,271,098 pairs together) |
| `iter6/pairs_seeded.npz` | Round seeded from surrogate states in Case A (659,342 pairs) |

D6 = iter1 + iter2 + iter3 + iter4 + iter6 = 2,184,110 pairs.

Each pair: state (T, Y of the 22 ARC22 transported species, p = 1 atm, h), time step dt in [1e-6, 1e-3] s,
and the ARC22 result Y(t+dt), T(t+dt) integrated at constant pressure and enthalpy with a stiff solver.
Flow states were used only as starting points; no state computed in a flow simulation is a label.

Checksums: `SHA256SUMS` (relative to the folder that holds these files).

## Mechanism
ARC_GRI30_NOx22: 22 transported + 21 quasi-steady species, reduced from GRI-Mech 3.0.

## Licence
CC BY 4.0 (proposed; choose on upload).
