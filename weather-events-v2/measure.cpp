// Build twice, using the previous and current source directories as include paths.
#include "events.cpp"
void bounds(const Mesh &m, float *&out) {
  *out++ = float(m.v.size());
  *out++ = float(m.f.size());
  V lo{1e8f, 1e8f, 1e8f}, hi = -lo;
  for (auto &v : m.v) {
    V p = v.p;
    lo = {min(lo.x, p.x), min(lo.y, p.y), min(lo.z, p.z)};
    hi = {max(hi.x, p.x), max(hi.y, p.y), max(hi.z, p.z)};
  }
  V size = m.v.empty() ? V{} : hi - lo;
  for (float v : {size.x, size.y, size.z})
    *out++ = v;
}
extern "C" void shapes(int id, float t, const float *e, float *out) {
  selectWorld(id);
  current->prepare(960, 540, t, e);
#if PREVIOUS
  bounds(current->land, out);
#else
  if (id == 4) {
    Mesh background;
    landscape(background, 4, false);
    bounds(background, out);
  } else
    bounds(current->land, out);
#endif
  bounds(current->land, out);
  bounds(current->objects, out);
  bounds(current->water, out);
}
#if !PREVIOUS
extern "C" void survey(float t, const float *e, float *out) {
  selectWorld(4);
  current->prepare(960, 540, t, e);
  for (auto p : gauges) {
    // Offset the target within the flat top, away from its triangulation diagonal.
    p.x += .073f;
    *out++ = p.x;
    *out++ = p.y;
    *out++ = p.z;
    Contact base{100, {}, {}, {}, 0, -1}, water = base;
    current->still.hit(p + Z * 8, -Z, base);
    current->liquid.hit(p + Z * 8, -Z, water);
    *out++ = base.p.z;
    *out++ = water.p.z;
    V dir = unit(p - current->cam.eye);
    Contact sight{800, {}, {}, {}, 0, -1};
    current->still.hit(current->cam.eye, dir, sight);
    *out++ = len(sight.p - p);
  }
}
extern "C" void loss(float clock, float power, float *out) {
  DustBank bank;
  bank.advance(clock, power);
  *out++ = bank.range;
  *out++ = bank.sample(0, .027f, 260).opacity;
  for (int j : {5, 4}) {
    auto v = guests[j];
    V p = V{v.x, v.y, ground(5, v.x, v.y) + v.height * .75f} - cameras[4].eye;
    *out++ = bank.sample(p.x / p.y, p.z / p.y, p.y).opacity;
  }
}
extern "C" void strata(float *out) {
  *out++ = cliffDepth;
  for (float v : beds)
    *out++ = v;
}
#endif
#if !PREVIOUS
// Count directly visible patches of the break zone, including the boat as an occluder.
extern "C" void crests(float t, const float *e, float *out) {
  selectWorld(1);
  current->prepare(960, 540, t, e);
  fill(out, out + 3, 0.f);
  if (!e[SWELL])
    return;
  for (int j = 0; j < 270; j++)
    for (int i = 0; i < 480; i++) {
      V origin = current->cam.eye;
      auto a = current->hit(origin, current->direction(i * 2 + 1, j * 2 + 1));
      if (a.mat != Water)
        continue;
      float x = a.p.x, y = a.p.y;
      if (Swell::breaker(x, y, t) <= 0)
        continue;
      float phase = Swell::phase(x, y, t);
      int k = int(roundf(phase / tau));
      if (k >= 0 && k <= 2 && abs(phase - k * tau) <= .12f)
        out[k] += 1;
    }
}
#endif
