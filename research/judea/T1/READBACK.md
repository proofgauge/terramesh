# T1 — one conservative local-water/talus control, numerical HOLD
2026-12-25. No render, branch or production edits. Fixed H0 not changed.
H0 file SHA256 10db77ba6c0984b5837512416946a5681e09de9df88e08291b0544f8f4202792, data b9b776969813535a6b62e145582db09a010e14227265e41cc2c97cd6dc173045. Original 256×256 nodal 8×8km field, 31.372549m spacing, 400m relative relief, seed20261225. No additional random samples. No photograph/DEM/third-party code used. Relevant original research read 2026-12-25: Mei, Decaudin & Hu, 2007, https://www-evasion.imag.fr/Publications/2007/MDH07/FastErosion_PG07.pdf §§3.1–3.5 (water increment, surface-driven flows, capacity, sediment transport, evaporation); Musgrave et al. 1989 https://dl.acm.org/doi/10.1145/74333.74337 / https://citeseerx.ist.psu.edu/document?doi=8af1ba21a954c910994f5ad599777640452a3d6b&repid=rep1&type=pdf (thermal/talus analogy). Neither solver is implemented/copied; T1 is deliberately an original local signed flux analogue, not calibrated shallow-water physics or historical geology. All material/flow/time assumptions ours. In particular 48 accumulated metres of pseudo-rain are a process parameter, not an actual meteorological forecast, event or duration.

Exact predeclared: 48 pseudoticks, 12 thermal, 50m movable layer above original H0−50m, rain1m/tick, evaporation0.1, D4 nonperiodic edge candidate0.2×min(dual areas)×water free surface difference, donor outgoing budget≤0.5 water volume. Capacity=min(0.15×donor water volume,0.7×sum(outgoing water volume×positive downslope sine)); dissolution25%, deposition35% of capacity difference, erosion limit0.5m per tick and active layer availability. Sediment advects with same water edges using original donor water/soil ratio. No clipping lost sediment, no height renormalization. All remaining water explicitly evaporated with remaining sediment redeposited locally. Talus30deg, candidate.08×min areas×slope excess height, donor≤.25 movable layer volume. One signed flux per existing interface, closed outer boundary. Equal-height flat/left-edge water/left-edge talus synthetic witnesses pass; no wrap or holes. D4 grid anisotropy, closed pits, single erodibility and no true velocity/suspended concentration dynamics are limitations.

## Actual output
- probe_T1.py SHA256 eeb73d5f40b92a0624d5f94af4e560e29147b47627fdadcd835aea8ded99b626
- H1.npy file aeb433e0cca0f4ef67f0cb1bd45d9d99a43ba7b32a4f267e6ca0c82397142921 and exact data fd7b6c5a05077026a2d07dcd9339f136bc2b0b9a1cfcd837d4088c4acf89d2a2
- fields.npz 2d68e641641942c57929b5c104f9a97a4b0c9ba70a3d50c216f939a96423a5ed, evidence.json 7b4f284e0d37d8b4612686afee4c00f96787e5e042238fabe4cbb9b7a41439ea
- Model .737095s CPU/elapsed .737054s / .737095s, repeat .556941s, exact equal for six arrays incl H1, hydraulic-only, excavated/deposited, flow, movable volume. Peak44,172KiB (43.14MiB) process RSS. Both generation targets met. No repeat with changed settings; required identical repeat only.
- All 61 checkpoints pass nonnegative finite values and mass budgets. Initial movable volume3.2e9m³; rain/evap each3.072e9m³, no external water/soil outflow. Max absolute solid residual9.53674e−7m³, relative gross processed6.38634e−13; water absolute4.76837e−7m³, relative rain2.19135e−16. Gross excavation/deposition each5,223,653.035625918m³ by independent readback, gross sediment transit30,495,091.907615267m³. Terminal suspended/water0. Talus gross0 because initial and final bed slope nowhere exceeds30deg; hydraulic-only and final bit-exact. No claim "thermal erosion achieved" on this input.
- Independently reconstructed H1 = H0+(stored movable_volume−50*dual_area)/dual_area bit-exact from persisted fields, same dual areas, minimum final movable volume12295.77m³, local net Δ vs gross deposition−excavation max discrepancy7.43e−14m. Both file and data hashes reverified. H0 unchanged by this work.
- Declared finite-volume mass weights use endpoint dual cell areas (corners1/4, noncorner boundary1/2, interior1), covering64e6m². Signed final bed volume change −7.56e−9m³. Exact integration of root's fixed triangulation differs at four corner vertex weights (diagonal corners1/3 and opposite corners1/6 instead of1/4): separate actual rendered-surface integral −0.866610m³, relative initial active volume2.71e−10. No mass drift claim for a different quadrature than the stated FV method.

## Common H0 and existing T0 exact read-only comparison
T0 old saved H0_legacy.npy SHA 1af6bf6cabe4637bb4f810328b60ed881f66af43eec48b872459f299400acca5, from old generator strength.38/24 steps with normalized input and output. T0 file/evidence identity verified; weighted statistics recomputed using identical dual areas and same D8 outlet graph. Original root T0 evidence used full uniform nodal area, so its RMS/volume differ from common endpoint-weighted numbers. These are deterministic comparisons, not T0 a measured mass/sediment model.

| metric | H0 | T0 | T1 |
|---|---:|---:|---:|
| dual-cell weighted RMS change m | 0 | 1.92738 | .0554983 |
| range change min,max m | 0,0 | −50.6706,+3.765 | −.857380,+.475570 |
| signed net bed volume m³ | 0 | −34,980,208.4595 | −7.56e−9 |
| central gradient slope p99 degrees |13.1865|20.9809|13.1503|
| central gradient slope max degrees |14.3946|57.0458|14.3258|
| D8 steepest downhill slope p99 degrees |12.9405|13.4558|12.9019|
| D8 steepest downhill slope max degrees |14.3797|57.0392|14.3135|
| central gradient >30deg cells |0|450|0|
| interior raw D8 pits |9|28|9|
| raw D8 outlet-connected area % |18.6713|14.6359|18.6636|
| D8 accumulation >=1km² cells |251|189|251|
| Laplacian RMS 1/m |.000289447|.00243965|.000288830|

D8 metric: local strictly descending direction using physical cardinal/diagonal lengths, deterministic neighbor order, boundary classified outlet for observation, no pit filling. This is not simulated water outflow (closed domain). Root's independent slope formula may differ; use exact metric definitions rather than mixing numbers. In T0 older thermal code uses wrapped neighbors and subtract-only flow; hydraulic ground edits scaled .35 while suspended edit unscaled; final normalize01 further disrupts conservation. T0 computed weighted net loss not a meaningful physical outflow.

**Decision HOLD against common valley-network criterion**. T1 conserves stated mass, is deterministic and fast, and does not induce T0's cliffs/extra pits. But shape change only ~5.55cm RMS on 400m relief and raw D8 outlet area remains 18.66%, far below common drainage criterion; no useful macro network originated. Numerical improvement does not imply visible artistic improvement. No imagery generated by this worker, no render claim. Do not re-tune rainfall, increase artificial soil capacity, lower talus angle, fill depressions opportunistically, or merge T1 into a different method. Preserve independent candidate and failure.
