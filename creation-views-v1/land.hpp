#pragma once
#include "math3.hpp"
struct Field {
  int id;
  float px, py;
  float height(float x, float y) const {
    float h = 0;
    if (id == 0) {
      // A strait. The rising, broken walls leave an open channel in the west.
      float a = x * .001f, b = y * .001f;
      float m = fabsf(a + .22f * b - .11f + .57f * sinf(1.6f * b + .25f));
      float r = ridge(a * .93f, b * .79f);
      float wall = 95 + 620 * r + 292 * fb(1.6f * a + .5f, b);
      h = wall * ramp(.13f, .89f, m + .28f * r) * ramp(.11f, 3.f, b) - 100 +
          45 * fb(x * .01f, y * .01f);
      h += 155 * ramp(4, 8, b) * r;
      float lobe = 9 - .006f * sq(x + 26) - .008f * sq(y - 13) +
                   5 * (ridge(x * .045f, y * .041f) - .44f);
      h = max(h, lobe);
    } else if (id == 1) {
      float d = hypotf(x, y);
      h = .17f * fb(.32f * x, .37f * y) + .52f * fb(.12f * x, .095f * y) - .23f;
      h += d * (.026f + .118f * ridge(x * .018f, y * .018f)) * ramp(12, 85, d);
    } else if (id == 2) {
      float r = hypotf(x, y);
      float cap = .0018f * (fb(x * 192, y * 192) - .52f) - .0018f * bell(r / .006f);
      h = mix(cap, -1.378f, ramp(.14f, .315f, r));
    } else if (id == 3) {
      float u = fb(.014f * x, .019f * y, 6);
      h = .025f * fb(5 * x, 5 * y) + .19f * fb(x * .49f, y * .44f) +
          .49f * fb(x * .13f, y * .16f) - .24f + .38f * sinf(x * .14f + y * .11f);
      h += 8 * (u - .45f) * ramp(0, 55, y) + .065f * y;
      h += y * ramp(81, 340, y) *
           (.136f * ridge(x * .0021f, y * .0028f) + .05f * fb(x * .00053f, y * .00065f));
    } else if (id == 4) {

      float dune = ramp(6, 32, y) * ramp(0, 10, x);
      float f = 1.2f * fb(x * .25f, y * .25f) + .18f * fb(x * 2, y * 2) - .68f;
      float rim = ramp(-12, 5, -x - .035f * y + 2.5f * fb(x * .14f, y * .17f));
      float esc =
          ramp(14, 24, y) * rim * ramp(2, -2, x) * (13 + 19 * ridge(.075f * x, .085f * y));
      float flow = y * .106f + x * .078f + 1.26f * sinf(.049f * x - .064f * y) +
                   .87f * sinf(.042f * y - .037f * x);
      float duneShade = .54f + .45f * cosf(x * .076f - y * .086f);
      float rip = 1.04f - sqrtf(.001f + sq(cosf(flow * .5f)));
      float dunes = ramp(13, 54, y) *
                    (min(y + x * .22f, 130.f) * (.121f * rip * (.61f + .72f * duneShade) +
                                                 .009f * fb(x * .009f, y * .018f)) +
                     .033f * y);
      float pool = ramp(7, 1, hypotf(x + 4, (y - 9) * .72f));
      h = f + .35f + .17f * ramp(0, 15, y) + esc + dune * dunes -
          f * .96f * ramp(22, 41, y) * dune - 1.75f * pool;
      if (x > 2 && y > 5)
        h += .29f * ramp(2, 9, x) * fb(.21f * x, .21f * y) * ramp(19, 7, y);
    } else {
      float a = (x - 70 - 117 * sinf(y * .0032f) - 325 * sinf(y * .00081f)) * .001f;
      float b = y * .001f;
      float m = fabsf(a);
      float hills =
          1260 * sq(.23f + .57f * ridge(x * .00038f, y * .00038f) + .21f * fb(b, 2 * a));
      h = hills * ramp(.025f, .89f, m + .065f * (fb(a * 16, b * 14) - .58f)) *
              ramp(.09f, 1.82f, b) -
          12;
      h = max(h, (.22f * fb(x * .22f, y * .19f) + 5.3f * fb(x * .022f, y * .018f) + .08f * x +
                  3) * ramp(92, 11, y) -
                     3.5f);
    }
    return h;
  }
  float z(float x, float y) const {
    // Level the small footprint (above the mean sea for the coastal platform).
    float r = hypotf(x - px, y - py);
    float r0 = id == 0 ? 5.6f : id == 2 ? .38f : 1.35f;
    float e = height(x, y);
    if (r >= r0 * 1.8f)
      return e;
    return mix(height(px, py), e, ramp(r0, r0 * 1.8f, r));
  }
  void build(Mesh &m, int nx, int ny) {
    // Power-law grid grows toward the skyline. Points near the lens stay close.
    float far[] = {14500, 1300, 5.6f, 2600, 405, 17800};
    float aft[] = {-85, -8, -.24f, -4, -6, -65};
    float broad[] = {14300, 1340, 4, 2700, 476, 17400};
    float p[] = {2.75f, 3, 2.2f, 3.9f, 3.45f, 3.4f};
    int k = m.v.size();
    for (int j = 0; j <= ny; j++) {
      float y = mix(aft[id], far[id], powf(float(j) / ny, p[id]));
      if (id == 1)
        y = -mix(aft[id], far[id], powf(float(ny - j) / ny, p[id]));
      for (int i = 0; i <= nx; i++) {
        float u = float(2 * i) / nx - 1;
        float x = copysignf(broad[id] * powf(fabsf(u), p[id]), u);
        int a = m.at({x, y, z(x, y)});
        if (i && j) {
          Kind mat = id == 4 && x > 2 && y > 12 ? DUNE : DIRT;
          m.quad(a, a - 1, a - nx - 2, a - nx - 1, W, mat);
        }
      }
    }
    (void)k;
  }
};
inline void person(Mesh &m, V p) {
  // Full-height figure in a long ochre wrap, with separate legs and two feet.
  V cloth = col(0xb87038), body = col(0x945639), belt = col(0x50352c);
  for (int i : {-1, 1}) {
    V a = p + X * (.112f * i);
    m.oval(a + V{.0f, .042f, .044f}, V{.057f, .128f, .044f}, belt, CLOTH, 12);
    m.stick(a + Z * .059f, a + Z * .84f, .043f, .082f, body, SKIN);
    V e = p + V{.235f * i, .035f, .99f};
    m.oval(p + V{.157f * i, 0, 1.298f}, {.101f, .106f, .112f}, cloth, CLOTH, 10);
    m.stick(p + V{.17f * i, 0, 1.313f}, e, .087f, .055f, cloth, CLOTH);
    m.stick(e, e + V{-.03f * i, .087f, -.231f}, .049f, .035f, body, SKIN);
    m.oval(e + V{-.03f * i, .10f, -.27f}, V{.036f, .038f, .066f}, body, SKIN);
  }
  m.stick(p + Z * .135f, p + Z * .924f, .266f, .146f, cloth, CLOTH, 13);
  m.stick(p + Z * .921f, p + Z * 1.343f, .15f, .191f, cloth, CLOTH, 11);
  m.stick(p + Z * .919f, p + Z * .963f, .16f, .157f, belt, CLOTH, 11);
  m.stick(p + Z * 1.34f, p + Z * 1.57f, .083f, .065f, body, SKIN);
  m.oval(p + Z * 1.33f, {.201f, .162f, .097f}, cloth, CLOTH, 14);
  m.oval(p + V{0, -.017f, 1.44f}, {.111f, .099f, .139f}, col(0xc8b899), CLOTH, 12);
  m.oval(p + Z * 1.564f, {.102f, .112f, .136f}, col(0xe5d8bb), CLOTH, 16);
  m.stick(p + V{0, -.096f, 1.304f}, p + V{0, -.038f, 1.6f}, .112f, .079f, col(0xe5d8bb), CLOTH,
          11);
  m.oval(p + V{.015f, .065f, 1.547f}, {.071f, .069f, .089f}, body, SKIN, 12);
}
