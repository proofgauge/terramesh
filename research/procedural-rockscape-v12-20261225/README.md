# Procedural rockscape V12: depth-based aerial perspective (art HOLD)
2026-12-25. One CPU2 320×180 8spp render: end-to-end 12.4895 s. This independent research branch does not modify production.

V10 source shape/camera/material/light identical; baseline decoded RGB exactly equals old V10 prototype. The recovered scene-linear EXR color management control differs from baseline by at most 2/255 per channel (mean .4533/255), so not an exact PNG re-encoding. Candidate differs from this same raw-control writer by max 77/255 and mean 1.9126/255. Compare raw-control.png to prototype.png. Actual depth/position agree within 1.338 mm. Stable terrain 37,326 pixels only; source sky/edge raw linear values untouched. No terrain light/shadow painted, no material or geometry alteration. Approximate single-scattering path-radiance method; not measured atmospheric optics or scientific weather simulation. The radiance anchor is actual rendered sky, sampled above the horizon. V11 volume noise is avoided. Actual distance effect is modest but compositional depth improved. Stop atmosphere iterations here.

Worst remaining visual defects:
1. Pale smooth outcrop caps read as snow/fabric rather than granular chalk/rock.
2. Far ridge silhouette and scale variation remain too simple to read as real landscape.
3. Mid-distance rock-wall fractures and foreground strata still look procedurally repetitive and staged.
Commercial art HOLD; not production-ready or historical reconstruction.

Observation references (no photograph, geometry or texture copied):
INPA, Tzfira/Nahal Tzeelim, accessed 2026-12-25, https://static.parks.org.il/wp-content/uploads/2019/09/5d79f29057cb7.jpeg ; USGS Zabriskie Point, https://www.usgs.gov/media/images/zabriskie-point (different geology, used only to observe distance contrast).

Reproduce: `blender --background --factory-startup --disable-autoexec --threads 2 --python rockscape.py -- --out <private-output-dir>` (consult script CLI). `exr_reader.py` is own limited uncompressed full-float scanline multilayer reader. Raw EXR omitted from repository; reproducible from included authored source. No external image assets.
