# pentagon_ring_autogen

True 10-segment pentagon-ring COCO scaffold.

## Files
- `pentagonRingCoco_run.m` — runner
- `pent10.m` — 10-segment ODE
- `pent10_bc.m` — closed-chain BCs
- `pent10_bc_DFDX.m` — BC Jacobian
- `plotringTwi.m` — plotting helper
- `debug_pentagon_notes.md` — notes from debugging

## Model
Segment order is:
- straight, corner, straight, corner, straight, corner, straight, corner, straight, corner

for a total of 10 segments (5 equal edges, 5 rounded corners).

## Geometry
- `cornerRadius_mm = 2` by default
- `edgeLength_mm = 80` gives perimeter 400 mm for a regular pentagon
- dimensionless lengths use radius as unit:
  - `l1 = edgeLength_mm/cornerRadius_mm - 2`
  - `l2 = 2*pi/5`

## Run
```matlab
cd('D:/OpenClaw test/pentagon_ring_autogen')
pentagonRingCoco_run('runName','pent_P400_R2','cornerRadius_mm',2,'edgeLength_mm',80);
```

## Notes
This is now organized as a true 10-segment scaffold in code structure. Final solver compatibility still depends on COCO's expected BVP/msbvp formulation details in your MATLAB environment.
