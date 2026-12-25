# Actual NASADEM reference statistics — scoped source PASS
2026-12-25 JST. Public tile N31E035, OpenTopography
https://opentopography.s3.sdsc.edu/raster/NASADEM/NASADEM_be/NASADEM_HGT_n31e035.tif,
15,009,726 B, SHA256 5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21,
actual 200, 6.976s bounded GET. NASA original DOI10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001,
distribution DOI10.5069/G93T9FD9. Original NASA CC0 as source-linked
confirmation, distributor metadata does not specify use license,
no redistribution/raw source or geography copied into project.
GDAL COG3601² signed Int16 metres, 1arcsec point EPSG4326, -32768 nodata;
vertical EGM96 per product documentation, not certified by horizontal
WKT. Single horizontal projection/resampling to EPSG32636, pitch
31.372549m, three independent fixed source centers (central study
region from Shtober-Zisu/Zissu 2024 DOI10.3390/land13101679;
latitude±.1° holdouts). Actual independent validation exact hashes,
no missing data all six arrays; inner 256 points endpoints 8km,
three inner domains nonoverlap, 384 halos overlap adjacent ~.959km
so not independent wide holdouts. Actual min elevations negative on
south land candidate; never treat negative height as nodata or ocean.
Largest ≤.5° connected8 flat component 4 cells, no wide flat water-like
region; not a checked water/urban/LULC mask. Actual terrain radar DEM
may include present-day structures/roads and vegetation; not ancient.
No full-source DEM or source-derived shape copied, only summary stats.

Independent and root actual identical strict raw D8/dual-cell metrics:
8km central/south/north relief519.741/547.779/487.005m;
slope median11.188/8.926/10.702°, p9019.389/18.658/20.228°;
raw outlet14.3576/6.7282/11.1357%, raw pits205/281/221.
Priority flood is separate diagnostic, not changed geometry: routed
100% through labeled fill/parent, modified .877/1.546/.906% of cells,
mean .01108/.02940/.01323m, max11.59/13.00/14.09m.
Conditioned drainage density at .25km² accumulation1.320/1.348/1.323
km/km² and at1km² .617/.736/.633, Strahler maxima3/4/4 at .25.
H0 synthetic median6.20/p9011.02, fill18.39%/mean5.168m/max95.56m.
T3 synthetic raw100%/0, median7.28/p9010.27, drainage density
.770/.494 at .25/1km². Both much flatter and fewer tributaries than
source, p10–p90 Laplacian magnitude approximately 0.0002–.0007/m
vs actual ~.004–.005/m. Prior raw>=.95 is artificial T3 algorithm
design target, not realism criterion: actual source fails it, but
that does not invalidate the old reported HOLD or change old test.
Distinguish conditioned flow route correctness from realistic
outlet/landform; actual DEM strict raw low connectivity may reflect
quantized heights, local microrelief/D8 discretization, real pits,
or modern features. Do not infer natural hydrology from source alone.
New T5 comparison must use source-grounded distributions and retain
raw and conditioned metrics separately, no arbitrary forced monotonic
surface. Domain-first larger synthetic generation before local crop,
source-first measured scale; not a copy or location match. No T5
synthesis/render in this step. Whole 8 cases metrics 12.016s CPU1
actual. User-facing no need to claim absolute geological calibration.
