# Pentagon ring debug notes

## Current issues observed
1. COCO warning: overdetermined problem / too few parameters activated.
2. `labs` empty after failed continuation, causing plotting index crash.

## Likely root causes
- The current 10-segment formulation is being passed through `bvp_isol2seg`, but the BC construction is acting like a periodic closed-chain problem with many stitched interfaces. This likely does not match COCO's expected closure count for a single `bvp_isol2seg` segment with a 130D state.
- The gauge constraints + closure/continuity likely still overconstrain the problem.
- The seed is duplicated across t0=[0,1], so the initial guess is constant in the collocation coordinate and may be too poor.

## Strong suspicion
A full 10-segment periodic chain should probably be implemented either:
- as an msbvp / multi-segment problem using explicit segment mesh structure, or
- as a single periodic ODE with one segment repeated by symmetry/parametrization.

The current 'flattened 130D state in one bvp_isol2seg' approach is structurally plausible, but the BC counting appears off by 6 constraints.

## Immediate pragmatic fixes applied
- Guard against empty labs in runner before plotting.
- Keep notes to revisit BC count / formulation.
