# Measured NASADEM native geometry — independent saved-only audit, 2026-12-25
Independent source /agent_notes/terramesh-measured-nasadem-independent-readback-20261225.py, SHA256 e00d82f12ba7264da2588a9b5a3eac836a9f3a7ddea8cf75d5ce95232ebae4ae, CPU1 system Python with installed GDAL and PROJ. No producer runner, generation, rendering, source edit, network, or public upload. The first independent attempt asserted the perimeter winding was positive while the ordered perimeter is clockwise; that checker-only mistaken sign was corrected, leaving the positive face winding gate unchanged. Final audit passed, 1.9588 seconds. Source TIFF SHA256 5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21, all actual files checked by hash.

Native 609 × 513 integer point lattice, 312,417 elevations, all source Int16 sample values exact with no resampling or vertical change. Negative samples 11,441, zero 453, no nodata. Independent direct UTM36N projection uses integer N31E035 longitude/latitude lattice rather than producer geotransform formula; difference 2.33 nm to stored world64, max f32 horizontal error 0.244139 mm. Positive projected area of each triangle; exact known grid topology, oriented shared edges, single disk, all non-adjacent perimeter segment AABBs disjoint, no overlap of consecutive edges, exact dyadic winding −1 at origin for clockwise traversal. Every safe rectangle interior point is included. GLB accessor count/type/offset/declared bounds and exact binary data validated, internal resource only, one neutral material. Analytic camera frustum using horizontal 35° and 640 × 426 confirms all downward rays to the minimum-height plane remain within the safe rectangle, min margin 1,841.88 m. This does not guarantee arbitrary horizon views, lighting or art. Actual renderer imported coordinates/topology reported exact by saved source log; independent audit did not reimport. Camera near/far clip follows from analytical forward depths and 2,600 m eye clearance.

License record retained: NASA LP DAAC confirmation CC0 at https://forum.earthdata.nasa.gov/viewtopic.php?t=5421; distribution at https://portal.opentopography.org/datasetMetadata?otCollectionID=OT.032021.4326.2 (Use License not provided). Original DOI 10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001, distribution DOI 10.5069/G93T9FD9. Source WGS84 / UTM36N horizontal; EGM96 vertical datum is product metadata, not identified independently from single band. SRTM Feb 11–21 2000 and later auxiliary fills, unknown per-pixel source and time. Validity mask flag 8 is a nodata mask, not NUM source index or SWB classification. Negative elevation does not establish water. Modern geometry, neutral material, no archaeology or historical faithful terrain assertion. 
## Exact independent stdout
```json
{
  "scope": "saved native geometry and camera-frustum proof; no rendering, historic terrain, or new source claim",
  "file_hashes": {
    "PLAN.md": "f607b630ced2c08d1fa94b7a495d1addff35ce58624ca24a16f6b811b4ac03b5",
    "measured_dem.py": "5dcecffc731d0380af255b0a62037401bbfe297d296f63a6125edad036d45c65",
    "actual/measured.glb": "68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d",
    "actual/geometry.npz": "01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481",
    "actual/provenance.json": "b5ac2dc09c6c9004cae322bea76fc8f37f44af13b8ca9a1fc952d325770175dd",
    "actual/camera-evidence.json": "5a6288b5dacb4d764849dc5143528ed20f714bd22a21cece3f8945d2854d22e9",
    "actual/camera-evidence-continuation.json": "5a6288b5dacb4d764849dc5143528ed20f714bd22a21cece3f8945d2854d22e9"
  },
  "source_shape": [
    3601,
    3601
  ],
  "native_window": [
    854,
    947,
    609,
    513
  ],
  "source_mask_flags": 8,
  "invalid": 0,
  "sample_count": 312417,
  "native_minmax": [
    -406,
    739
  ],
  "negative_count": 11441,
  "zero_count": 453,
  "longitude_latitude_max_deg_error": 7.105427357601002e-15,
  "horizontal_proj_max_m_error": 2.3283064365386963e-09,
  "horizontal_f32_max_m_error": 0.0002441393444314599,
  "vertical_m_error": 0.0,
  "triangles": 622592,
  "edges": 935008,
  "boundary": 2240,
  "euler": 1,
  "minimum_projected_area_m2": 405.5036096572876,
  "minimum_surface_area_m2": 405.5037417411804,
  "projected_total_m2": 252675130.8271431,
  "surface_total_m2": 260661779.49349067,
  "exact_dyadic_nonadjacent_boundary_aabb_pairs": 0,
  "winding": -1,
  "safe_rectangle_m": [
    -7843.388671875,
    -7726.62060546875,
    7836.95947265625,
    7701.7919921875
  ],
  "normal_max_component_error": 2.980225333182318e-08,
  "normal_unit_error": 4.079388915556592e-08,
  "core8": 78833,
  "core2": 4933,
  "glb_accessors_bits_exact": true,
  "cameras": [
    {
      "name": "west",
      "analytic_corner_max_error_m": 0.0036674295715783956,
      "min_corner_margin_m": 2843.0754447733216,
      "eye_margin_m": 2843.388671875,
      "corner_forward_t_range_m": [
        5252.71752189485,
        10444.9731928329
      ],
      "most_shallow_corner_dz": -0.35854567846758406
    },
    {
      "name": "southwest",
      "analytic_corner_max_error_m": 0.008937220440202509,
      "min_corner_margin_m": 1841.8768049670598,
      "eye_margin_m": 4191.086669921875,
      "corner_forward_t_range_m": [
        5252.7175423279,
        10444.973298450112
      ],
      "most_shallow_corner_dz": -0.35854567484205113
    }
  ],
  "wall_s": 1.9587575770128751
}

```
