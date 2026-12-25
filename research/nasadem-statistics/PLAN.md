# One official DEM tile reference, statistics only
2026-12-25 JST. Propmesh shape progress preserved and color-only
HOLD; its separate numerical pore comparator continues. Terramesh
prior T3 and T4 HOLD (visible outer edge; extension fails), no repeated
minor tweaks. Before T5, analyze an actual measured desert terrain.
OpenTopography public unsigned distribution, DOI10.5069/G93T9FD9,
source product NASA NASADEM_HGT.001 DOI10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001.
Metadata https://portal.opentopography.org/datasetMetadata?otCollectionID=OT.032021.4326.2;
original NASA LP DAAC CC0 policy confirmation
https://forum.earthdata.nasa.gov/viewtopic.php?t=5421;
redistribution/license attribution separately record, raw DEM never
committed/copied into generated terrain. Public actual distribution
HEAD 200 2026-12-25, Content-Length15,009,726 bytes, image/tiff,
Accept-Ranges bytes, official endpoint
https://opentopography.s3.sdsc.edu/raster/NASADEM/NASADEM_be/NASADEM_HGT_n31e035.tif.
One tile GET only, no credentials, cap exactly expected body length
and 20MiB, timeout45s, HTTPS only, no redirects to another host.
Keep raw source local, verify exact SHA256/bytes, TIFF signature,
GDAL info and source projection/datum/nodata/units. No install,
existing system GDAL3.10.3. Copernicus public fallback HEAD200
41,402,019 bytes but do not download second provider; different
vertical datum and DSM.
Reference-region source Shtober-Zisu/Zissu 2024, Land 13(10)1679,
https://www.mdpi.com/2073-445X/13/10/1679, study area near
Bir el-Umdan at 31°39′57.5″N, 35°19′17.9″E, mixed chalk/marl.
Fixed analysis window center approx(35.3216389,31.6659722) degrees
and two predeclared ±0.10° latitude holdout centers, same longitude.
Not a historical scene reconstruction or exact target of the
previous generated hills. Source geology/modern activity may vary.
No source DEM surface reuse; only distribution/statistical descriptors
of source, report modern terrain artifacts and water/nodata. Do not
treat below sea level as nodata. Georeproject once WGS84/UTM36N
EPSG32636, bilinear, fixed 8000m endpoints at 256 samples per side
(dx=8000/255=31.372549m). Wider 384 samples for domain-first
statistics same pitch, 383 intervals ~12.016km; no artificial
camera line-of-sight conceal. Analyze actual source mask/land
before accepting sample. Whole data tile is DSM-like radar
elevation with modern features and resolution, not pure terrain
at biblical era. Target to measure elevation quantiles/HI, slopes,
curvature, directed flow and raw pits versus conditioned drainage,
not unrealistically force raw100% based on old procedural metric.
If source window includes water/major modern structures or nodata
record limitations; do not cherry-pick replacement at this stage.
No renderer or T5 synthesis in this acquisition step.
