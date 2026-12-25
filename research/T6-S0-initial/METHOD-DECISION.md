# T6 initial terrain method comparison, before generation
2026-12-25 JST. Problem identified by T5: initial inner relief 674.7m
and local r32 relief248.3m already exceeded source bounds, entire
domain's storage debt ~258M m³, incision max121.98m at step7. Reducing
the dose or raising cap would not repair initial macro geometry.
We compared two independently proposed representations:

S0 aggregate spectral surrogate. Fit plane and Hann-window radial
power on 3 real 8-km NASADEM source windows; never transfer source
phases or locations. Fixed median band energy, preregistered parent
coefficient normalization to actual measured detrended RMS50.263m,
1024² parent at existing pitch, independent seed20261225 phases.
No power at unsupported >8km wavelengths beyond explicitly authored
uniform +Y regional plane. Crop once to wide640. Parent analytical
discrete-gradient RMS expectation .268m/m; no actual crop prediction.
Pros: macro/multiscale energy is directly linked to measured source
statistics, low complexity, one fast test. Cons: phase-only random
surface may lack physical ridge/valley topology and initial storage
may fail. Perron et al. 2008 DOI10.1029/2007JF000866 actually distinguish
measured landscapes from random surfaces despite spectra; 2009
DOI10.1038/nature08174 shows physical process governs valley spacing.
No claim S0 is terrain final.

W0 multiple disjoint independent outlet watershed and Y-valley
cross-profile with shared crests. Génevaux et al. 2013
DOI10.1145/2461912.2461996 hydrology-driven graph material, source
branch angle context as previous diagnostic, not transplant their
geometry. Example multi-outlet trees and asymmetrical branches,
bounded macro residual (ours), broad slope profiles. Shallow local
negative-only perturbations with pointwise amplitude a_i. For fixed
boundary and a finite mesh graph, minimax fill operator F is monotone:
H=H0-d, d>=0 ⇒ F(H)≤F(H0); fill debt F(H)-H≤F(H0)-H0+d.
This can bound added depression depth/storage without imposing
single-root raw100. Pros: explicit outlet/ridge/branch topology,
shallow storage controllable by geometry. Cons: graph-specific
geometry requires more authored branch dimensions, possible regular
artificial valleys; independent actual D8/PL preflight necessary.
Not actual terrain/source shape, no algorithm code copied.
DECISION S0 one fixed initial-only numerical preflight first because
T5's primary failure was macro geometry, measured source envelope
supports a low-complexity aggregate quantitative hypothesis.
Do not run W0 simultaneously to cherry-pick. If S0 fails, identify
actual failure and only then decide a different W0 test. S0 initial
metrics/source spectrum/whole-domain shallow storage/camera clearance
and exact continuous periphery gate; stream densities/branching
reported as initial diagnostics, old T5 gate unchanged; T6 final
source density/hierarchy stays separate strict prior final gate.
No erosion if initial preflight fails. No actual terrain render,
source DEM or phase transfer, new dependency, branch, or paid asset.
