#pragma once
#include "rays.hpp"

// The shoal is almost level. +Y points east, +X south. All samples are
// functions of seconds and position, independent of frame order.
inline float ramp(float a, float b, float v) {
  return smooth((v - a) / (b - a));
}
inline float bell(float x) { return expf(-x * x); }
inline float ridge(float n) { return 1 - abs(2 * n - 1); }
inline float axisY(float y, float w) {
  return (.058f * sinf(.069f * y + .4f) + .061f * sinf(.171f * y - .5f) +
          .055f * (noise(y * .09f, 41) - .5f)) *
         min(22.f, w);
}
float bed(float x, float y) {
  float s = fb(x * .44f + noise(x, y * .25f) * .35f, y * .31f);
  float sand = sin(12.6f * x + 3.2f * y + 13 * s + 2.41f * fb(3 * x, 1.6f * y));
  float pool = 1.25f * bell((x - 2.6f) * .468f) * bell((y - 1.43f) * .358f);
  return .173f * (s - .424f) + .0037f * sand * ramp(.12f, .8f, s) +
         .088f * (noise(x * .16f - 5, y * .105f) - .416f) - .061f * pool;
}
struct Datum {
  float z, u, v, foam, crest, front, rush, fade;
};
struct Tide {
  float h, w, t;
  int seed;
  Field outer;
  static constexpr float level = 1.34f;
  Tide(float height, float width, float seconds, int key)
      : h(height), w(width), t(seconds), seed(key),
        outer(Request{Sea, 0, key, 0, 0, 30.f, .6f, .7f, 7.f, 1, 0}) {}
  float open(float y) const {
    return ramp(6.04f, 14.82f,
                t + min(3.1f, .052f * y) + .76f * noise(.071f * y, seed + 17));
  }
  float closing(float y) const {
    return ramp(25.11f, 30.821f,
                t + min(1.25f, .048f * y) + .54f * noise(y * .091f, seed + 5));
  }
  float margin(float x, float y) const {
    float a = x - axisY(y, w);
    return (1 - ramp(w * .5f + 22, w * .5f + 37, abs(a))) *
           (1 - ramp(128, 196, y)) * (1 - ramp(-26, -59, y));
  }
  float toe(int side, float y) const {
    float flow = y + 1.4f * t;
    float c = closing(y), q = open(y);
    float irregular = .53f * sinf(.49f * flow + side * 21) +
                      .73f * (fb(y * .315f + seed, side * 3 + t * .335f) - .5f);
    float reach =
        w * .5f * (q * (1.0f - 1.41f * c)) + irregular * min(w * .059f, 1.f);
    return axisY(y, w) + side * reach;
  }
  // Options are evaluated in physical coordinates; the unmodified Water
  // state is returned beyond the band, with only its vertical datum offset.
  Datum sample(float x, float y) const {
    State sea = outer.eval(x, y, t);
    float base = level + sea.z;
    float mask = margin(x, y);
    if (mask == 0)
      return {base, sea.u, sea.v, sea.foam, 0, 0, 0, 0};

    float along = y + t * 1.58f, k = seed * 1.67f;
    float a = open(y), b = closing(y);
    float rise = ramp(.08f, 1, a), rush = 4 * b * (1 - b);
    float centre = axisY(y, w);
    float edgeBlend = ramp(-.71f, .71f, x - centre);
    float front = mix(toe(-1, y) - x, x - toe(1, y), edgeBlend);
    float width = 1.28f + .19f * h;
    float wall = rise * (1 - ramp(.081f, .978f, b));
    float dx = front / width;
    float fold = fb(along * .121f + k, x * .214f - t * .27f);
    float comb = noise(.402f * along + k, .367f * x - .684f * t);
    float act = ramp(0, 5, t);
    float underlying =
        level + .029f * (1 - act) * sea.z +
        (.21f + act * .79f) *
            (.89f * sea.z +
             .32f * sinf(.87f * y - .41f * x + 2.09f * t + fold * 1.79f) +
             .135f * sinf(.48f * y + .302f * x + 1.644f * t) +
             .56f * (fold - .5f));
    float curve = dx + .32f * (fold - .5f) + .051f * (comb - .5f);
    float step = ramp(-.038f, 1.092f, curve);
    float before =
        mix(underlying, -.286f + .144f * (comb - .5f) + .126f * sea.z,
            ramp(.0f, .83f, a) * (1 - ramp(.657f, 1, b)));
    float outside = mix(underlying, base, ramp(8, 30, front));
    float body = mix(before, outside, step);
    float lip = bell((curve - 1.06f) * 2.9f);
    float swell = fb(.086f * along + k, .47f * t + .16f * x);
    float bulk = (h - level) * wall * step *
                 expf(-.148f * max(0.f, front - 1.13f * width));
    float rollers =
        .11f * sinf(.65f * along + 1.629f * (2 * edgeBlend - 1) + .35f * x) +
        .071f * sinf(.443f * y - .54f * t + .48f * x);
    body += bulk * (.955f + .56f * (swell - .5f) + .29f * (comb - .5f) +
                    rollers + .095f * lip);
    float edge = bell((front - .54f) * 1.21f);
    float chop = fb(1.5f * along + seed, x * 1.413f + t);
    body += h * wall * (.136f * lip + .061f * step) * (chop - .5f);
    float under = bell((front + .172f) * 1.77f);
    body += wall * under * (.265f + .81f * (chop - .5f)) * (1 - rush);
    body += rise * (1 - b) * edge * (.176f + sea.z + .486f * (fold - .5f));
    float crash = bell((front - .884f) / 2.56f);
    // The far shore leads the return by at most 2.1 seconds. Ease in
    // this bound before any returning surge reaches the visible corridor.
    float lead = mix(.047f * y, min(2.1f, .047f * y), ramp(16, 20, t));
    float meet =
        bell((t + lead - 29.069f) * 1.28f) * bell((x - axisY(y, w)) * .163f);
    body += h * (crash * rush * (.067f + .135f * fold) +
                 .17f * meet * (1 + .91f * (comb - .5f)));
    float froth =
        lip * wall * (.25f + .57f * comb) +
        rise * (edge * (.076f + .42f * swell) + .55f * under) +
        .183f * crash * rush + .321f * meet +
        .621f * (1 - a) * act * ramp(.158f, .41f, underlying - level) +
        .096f * b * (1 - ramp(30, 32, t));
    float drift = act * 2.07f * (1 - .59f * b);
    float speed =
        w * .5f * (.17f * 4 * a * (1 - a) - .351f * rush) * bell(front / 7);
    return {mix(base, body, mask),
            sea.u + mask * (2 * edgeBlend - 1) * speed,
            sea.v - mask * drift,
            mix(sea.foam, sat(froth), mask),
            lip * wall * mask,
            front,
            (rush * crash + meet) * mask,
            mask};
  }
  void surface(Mesh &m) const {
    const int nx = 228, ny = 335;
    int s = m.v.size();
    m.v.resize(s + (nx + 1) * (ny + 1));
    m.f.reserve(m.f.size() + nx * ny * 2);
#pragma omp parallel for schedule(static)
    for (int i = 0; i <= ny; i++) {
      float u = float(i) / ny;
      float y = -10 + 53 * u + 45 * powf(u, 4) + 165 * powf(u, 16) -
                56 * powf(1 - u, 20);
      for (int j = 0; j <= nx; j++) {
        float a = float(2 * j) / nx - 1;
        float x = (w * .54f + 7.4f) * a + 5 * a * a * a +
                  copysignf(235 * powf(abs(a), 21), a);
        Datum d = sample(x, y);
        int idx = s + i * (nx + 1) + j;
        m.v[idx] = {{x, y, d.z}, {}, {d.crest, d.front, d.rush}, d.foam};
      }
    }
    for (int i = 0; i <= ny; i++)
      for (int j = 0; j <= nx; j++) {
        int k = s + i * (nx + 1) + j;
        V dx = m.v[k + (j < nx)].p - m.v[k - (j > 0)].p;
        V dy = m.v[k + (i < ny) * (nx + 1)].p - m.v[k - (i > 0) * (nx + 1)].p;
        m.v[k].n = unit(cross(dx, dy));
        if (i && j)
          m.quad(k - nx - 2, k - nx - 1, k, k - 1, Water);
      }
  }
};
