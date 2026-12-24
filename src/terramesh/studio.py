"""Zero-dependency dark-mode local web studio for interactive terramesh preview & export."""

from __future__ import annotations

import io
import json
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

from .exporter import build_glb_bytes, build_heightmap_png_bytes, build_obj_mtl_strings
from .generator import generate_terrain
from .presets import list_presets
from .renderer import render_terrain


def _parse_params(query: dict[str, list[str]]) -> dict[str, object]:
    def _get_str(k: str, default: str) -> str:
        vals = query.get(k)
        return vals[0] if vals and vals[0] else default

    def _get_int(k: str, default: int, lo: int, hi: int) -> int:
        try:
            v = int(_get_str(k, str(default)))
        except ValueError:
            v = default
        return max(lo, min(hi, v))

    def _get_float(k: str, default: float | None, lo: float, hi: float) -> float | None:
        raw = query.get(k)
        if not raw or raw[0] == "":
            return default
        try:
            v = float(raw[0])
        except ValueError:
            return default
        return max(lo, min(hi, v))

    return {
        "preset": _get_str("preset", "alpine-peaks"),
        "seed": _get_int("seed", 1042, 0, 999999),
        "resolution": _get_int("resolution", 112, 48, 192),
        "erosion": _get_float("erosion", None, 0.0, 1.0),
        "relief": _get_float("relief", None, 0.15, 1.4),
        "water": _get_float("water", None, 0.0, 0.8),
        "azimuth": _get_float("azimuth", None, -360.0, 360.0),
    }


def render_studio_html() -> str:
    presets_json = json.dumps(
        [
            {
                "key": p.key,
                "title": p.title,
                "subtitle": p.subtitle,
                "seed": p.default_seed,
                "erosion": p.erosion_strength,
                "relief": p.relief_scale,
                "water": p.water_level,
                "azimuth": p.default_azimuth,
            }
            for p in list_presets()
        ]
    )
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>terramesh Studio — Procedural 3D Terrain Generator</title>
<style>
  :root {{
    --bg: #0b0f17; --panel: #121824; --border: #253146;
    --text: #e8eef7; --muted: #8fa6c4; --accent: #38bdf8;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: system-ui, -apple-system, sans-serif;
    background: var(--bg); color: var(--text); display: grid;
    grid-template-columns: 320px 1fr; min-height: 100vh;
  }}
  aside {{
    background: var(--panel); border-right: 1px solid var(--border);
    padding: 20px; display: flex; flex-direction: column; gap: 14px;
  }}
  h1 {{ margin: 0; font-size: 1.2rem; letter-spacing: 0.04em; }}
  .tag {{ font-size: 0.78rem; color: var(--muted); margin-top: -8px; }}
  label {{ display: flex; flex-direction: column; gap: 5px; font-size: 0.84rem; color: var(--muted); }}
  select, input[type=number], input[type=range] {{
    width: 100%; background: #0d131d; color: var(--text);
    border: 1px solid var(--border); border-radius: 6px; padding: 7px 9px;
  }}
  .val {{ float: right; color: var(--accent); font-family: monospace; }}
  .btns {{ display: grid; grid-template-columns: 1fr 1fr; gap: 8px; margin-top: 6px; }}
  button, a.btn {{
    text-align: center; text-decoration: none; cursor: pointer;
    background: #1b283d; color: var(--text); border: 1px solid var(--border);
    border-radius: 7px; padding: 9px 10px; font-size: 0.84rem; font-weight: 600;
  }}
  button.primary, a.btn.primary {{ background: #0284c7; border-color: #38bdf8; color: #fff; }}
  main {{
    display: flex; flex-direction: column; align-items: center;
    justify-content: center; padding: 24px; gap: 12px;
  }}
  #preview {{
    max-width: 100%; border-radius: 10px; border: 1px solid var(--border);
    box-shadow: 0 20px 50px rgba(0,0,0,0.55); background: #090d15;
  }}
  #status {{ font-family: monospace; font-size: 0.82rem; color: var(--muted); }}
</style>
</head>
<body>
  <aside>
    <h1>TERRAMESH STUDIO</h1>
    <div class="tag">MIT Commercial-Use 3D Terrain Generator</div>
    <label>Biome Preset
      <select id="preset"></select>
    </label>
    <label>Seed
      <input id="seed" type="number" min="0" max="999999" value="1042" />
    </label>
    <label>Resolution <span class="val" id="resVal">112</span>
      <input id="resolution" type="range" min="48" max="192" step="16" value="112" />
    </label>
    <label>Erosion Strength <span class="val" id="eroVal">0.72</span>
      <input id="erosion" type="range" min="0" max="1" step="0.02" value="0.72" />
    </label>
    <label>Relief Height <span class="val" id="relVal">0.68</span>
      <input id="relief" type="range" min="0.20" max="1.20" step="0.02" value="0.68" />
    </label>
    <label>Water Level <span class="val" id="watVal">0.22</span>
      <input id="water" type="range" min="0" max="0.75" step="0.01" value="0.22" />
    </label>
    <label>Camera Azimuth <span class="val" id="aziVal">38°</span>
      <input id="azimuth" type="range" min="0" max="360" step="5" value="38" />
    </label>
    <div class="btns">
      <button class="primary" id="renderBtn">Render Preview</button>
      <button id="randBtn">Random Seed</button>
    </div>
    <div class="btns">
      <a class="btn primary" id="dlGlb" download>Download .GLB</a>
      <a class="btn" id="dlObj" download>Download .OBJ</a>
      <a class="btn" id="dlPng" download style="grid-column: span 2;">Download 16-bit Heightmap .PNG</a>
    </div>
  </aside>
  <main>
    <img id="preview" width="840" height="540" alt="Terrain 3D preview" />
    <div id="status">Ready.</div>
  </main>
<script>
const PRESETS = {presets_json};
const $ = id => document.getElementById(id);
PRESETS.forEach(p => {{
  const o = document.createElement('option');
  o.value = p.key; o.textContent = p.title + ' — ' + p.subtitle;
  $('preset').appendChild(o);
}});
function applyPresetDefaults() {{
  const p = PRESETS.find(x => x.key === $('preset').value) || PRESETS[0];
  $('seed').value = p.seed;
  $('erosion').value = p.erosion;
  $('relief').value = p.relief;
  $('water').value = p.water;
  $('azimuth').value = p.azimuth;
  syncLabels();
}}
function syncLabels() {{
  $('resVal').textContent = $('resolution').value;
  $('eroVal').textContent = Number($('erosion').value).toFixed(2);
  $('relVal').textContent = Number($('relief').value).toFixed(2);
  $('watVal').textContent = Number($('water').value).toFixed(2);
  $('aziVal').textContent = $('azimuth').value + '°';
}}
function qs() {{
  return new URLSearchParams({{
    preset: $('preset').value,
    seed: $('seed').value,
    resolution: $('resolution').value,
    erosion: $('erosion').value,
    relief: $('relief').value,
    water: $('water').value,
    azimuth: $('azimuth').value,
  }}).toString();
}}
function updateLinks() {{
  const q = qs();
  const base = $('preset').value + '-' + $('seed').value;
  $('dlGlb').href = '/api/export.glb?' + q; $('dlGlb').download = base + '.glb';
  $('dlObj').href = '/api/export.obj?' + q; $('dlObj').download = base + '.obj';
  $('dlPng').href = '/api/export.png?' + q; $('dlPng').download = base + '-heightmap.png';
}}
function refreshPreview() {{
  syncLabels(); updateLinks();
  $('status').textContent = 'Synthesizing & raymarching terrain...';
  $('preview').onload = () => {{ $('status').textContent = 'Rendered ' + $('preset').value + ' (seed ' + $('seed').value + ')'; }};
  $('preview').src = '/api/render.png?' + qs() + '&_t=' + Date.now();
}}
$('preset').addEventListener('change', () => {{ applyPresetDefaults(); refreshPreview(); }});
['resolution','erosion','relief','water','azimuth'].forEach(id => $(id).addEventListener('input', syncLabels));
$('renderBtn').addEventListener('click', refreshPreview);
$('randBtn').addEventListener('click', () => {{ $('seed').value = Math.floor(Math.random() * 99999); refreshPreview(); }});
applyPresetDefaults();
refreshPreview();
</script>
</body>
</html>
"""


def handle_studio_request(path: str) -> tuple[int, str, bytes, dict[str, str]]:
    """Pure request dispatcher for terramesh studio (also used directly by unit tests)."""
    parsed = urlparse(path)
    route = parsed.path
    params = _parse_params(parse_qs(parsed.query))

    if route in ("/", "/index.html"):
        return HTTPStatus.OK, "text/html; charset=utf-8", render_studio_html().encode("utf-8"), {}

    if route == "/api/presets":
        payload = [{"key": p.key, "title": p.title, "subtitle": p.subtitle} for p in list_presets()]
        return HTTPStatus.OK, "application/json", json.dumps(payload).encode("utf-8"), {}

    if route in ("/api/render.png", "/api/export.glb", "/api/export.obj", "/api/export.png"):
        terrain = generate_terrain(
            str(params["preset"]),
            seed=int(params["seed"]),
            resolution=int(params["resolution"]),
            erosion_strength=params["erosion"],  # type: ignore[arg-type]
            relief_scale=params["relief"],  # type: ignore[arg-type]
            water_level=params["water"],  # type: ignore[arg-type]
        )
        base = f"{terrain.preset.key}-{terrain.seed}"
        if route == "/api/render.png":
            img = render_terrain(
                terrain,
                width=840,
                height=540,
                azimuth_deg=params["azimuth"],  # type: ignore[arg-type]
                show_hud=True,
            )
            buf = io.BytesIO()
            img.save(buf, format="PNG")
            return HTTPStatus.OK, "image/png", buf.getvalue(), {}
        if route == "/api/export.glb":
            return (
                HTTPStatus.OK,
                "model/gltf-binary",
                build_glb_bytes(terrain),
                {"Content-Disposition": f'attachment; filename="{base}.glb"'},
            )
        if route == "/api/export.obj":
            obj_text, _ = build_obj_mtl_strings(terrain, mtl_filename=f"{base}.mtl")
            return (
                HTTPStatus.OK,
                "text/plain; charset=utf-8",
                obj_text.encode("utf-8"),
                {"Content-Disposition": f'attachment; filename="{base}.obj"'},
            )
        if route == "/api/export.png":
            return (
                HTTPStatus.OK,
                "image/png",
                build_heightmap_png_bytes(terrain),
                {"Content-Disposition": f'attachment; filename="{base}-heightmap.png"'},
            )

    return HTTPStatus.NOT_FOUND, "text/plain; charset=utf-8", b"Not Found", {}


class _StudioHandler(BaseHTTPRequestHandler):
    def do_GET(self) -> None:  # noqa: N802
        try:
            status, content_type, body, extra_headers = handle_studio_request(self.path)
        except ValueError as exc:
            status = HTTPStatus.BAD_REQUEST
            content_type = "text/plain; charset=utf-8"
            body = str(exc).encode("utf-8")
            extra_headers = {}

        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        for k, v in extra_headers.items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, format: str, *args: object) -> None:  # noqa: A002
        return


def run_studio(host: str = "127.0.0.1", port: int = 8765) -> None:
    server = ThreadingHTTPServer((host, port), _StudioHandler)
    print(f"terramesh studio running at http://{host}:{port}  (Ctrl+C to stop)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
