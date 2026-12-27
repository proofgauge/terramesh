#pragma once
#include "tide.hpp"
constexpr int Ground = 30, Weed = 31, Luggage = 32, Traveler = 33, Land = 34;
constexpr int nx = 392, ny = 664;
constexpr float x0 = -23.52f, groundY = -11.52f, dx = .12f, dy = .18f;
struct Shoal {
  Mesh m;
  // Interpolate the same triangles the camera sees, including the diagonal.
  float ground(float x, float y) const {
    float u = clamp((x - x0) / dx, 0.f, nx - .001f),
          v = clamp((y - groundY) / dy, 0.f, ny - .001f);
    int i = int(u), j = int(v), k = j * (nx + 1) + i;
    u -= i;
    v -= j;
    return (1 - max(u, v)) * m.v[k].p.z + min(u, v) * m.v[k + nx + 2].p.z +
           max(0.f, u - v) * m.v[k + 1].p.z +
           max(0.f, v - u) * m.v[k + nx + 1].p.z;
  }
  explicit Shoal(int seed) {
    patch(m, nx, ny, Ground, [](float u, float v) {
      float x = x0 + u * dx * nx, y = groundY + v * dy * ny;
      return Vertex{{x, y, bed(x, y)}, {}, white, 0};
    });
    RNG g{unsigned(seed * 127 + 190)};
    // Beach wrack and groups of rounded slate, all rooted in the actual mesh.
    for (int i = 0; i < 291; i++) {
      V p = {g(-13, 13), g(-5, 36), 0};
      float scale = g(.016f, .179f);
      if (p.y > 9 && abs(p.x) < 5)
        continue;
      if (i < 95) {
        p = {g(-7, 7), g(-2, 12), 0};
        if (abs(p.x) < 1.1f)
          continue;
      }
      for (int k = g.pick(9) + 3; k >= 0; k--) {
        V a = p + g.disk(.94f);
        float r = scale * sq(g(.19f, 1));
        a.z = ground(a.x, a.y) + r * .031f;
        m.oval(a, ray(g.angle()) * r * 1.65f, r * .711f,
               mix(rgb(0x393337), rgb(0xb6986c), g()), 8, 5, Stone);
      }
      if (i % 4 != 0)
        continue;
      for (int j = 0; j < 11; j++) {
        V origin = p + g.disk(.14f);
        float span = g(.18f, .989f), angle = g(-.81f, .81f);
        V dir = ray(-1.71f + angle);
        V col = mix(rgb(0x20240b), rgb(0x877139), g());
        patch(m, 1, 13, Weed, [&](float u, float s) {
          V a = origin + dir * (span * s) +
                cross(dir, Z) * (.059f * sinf(6 * s + angle) +
                                 .034f * (u - .5f) * sinf(pi * s));
          a.z = ground(a.x, a.y) + .004f + .029f * sq(sinf(8 * s + angle)) -
                .056f * bell(s * 12);
          return Vertex{a, {}, col, 0};
        });
      }
    }
    // Low distant shore. The cloud pillar is in front of this skyline.
    patch(m, 472, 31, Land, [&](float u, float v) {
      float ang = tau * u, r = 225 + v * 71 + 11 * noise(ang * 13, 21);
      V p = ray(ang) * r;
      p.z = -2 +
            v * (2 + 33 * fb(ang * 9, 4.2f * v) + 9 * noise(ang * 21, 2 + v));
      return Vertex{p, {}, rgb(0x54505c), 0};
    });
  }
};
struct Procession {
  Mesh m;
  vector<V> feet;
  float worstGap = 0;
  Procession(Tide const &sea, const Shoal &land, bool present) {
    if (!present)
      return;
    RNG g{unsigned(34057 + sea.seed)};
    float u = sea.t - 16;
    for (int row = 0; row < 39; row++) {
      int count = row == 0 ? 1 : 1 + g.pick(3);
      for (int i = 0; i < count; i++) {
        float height = row == 0 ? 1.70f : g(1.49f, 1.849f);
        if (i == 1 && row % 4 == 0)
          height = g(1.07f, 1.36f);
        float speed = .789f + .039f * sinf(row * 3.644f);
        float duration = g(1.082f, 1.351f);
        float offset = g();
        float phase = u / duration + offset, a = phase * tau;
        float start = 14.631f + 1.927f * row + g(-.33f, .282f);
        float y = start + u * speed;
        float lane = (i - .5f * (count - 1)) * 1.054f + g(-.21f, .21f);
        if (!row)
          lane = -.298f;
        auto path = [&](float y) { return lane + .53f * axisY(y, sea.w); };
        auto core = [&](float x, float y) {
          return V{x, y, land.ground(x, y)};
        };
        V p = core(path(y), y);
        V fwd = unit(V{path(y + .5f) - path(y - .5f), 1, 0}),
          right = cross(fwd, Z);
        float s = height / 1.7f, walk = .014f * sinf(2 * a - .66f);
        V wool = mix(rgb(0x25180e), rgb(0x9e6744), g() * .73f);
        V hood = mix(rgb(0x3d2f25), rgb(0xc39d71), g());
        auto at = [&](float x, float l, float z) {
          return p + (right * x + fwd * l + Z * (z + walk)) * s;
        };
        V hip = at(.02f * sinf(a), 0, .87f);
        V shoulder = at(0, .071f, 1.375f);
        m.tube({at(0, -.063f, .189f), at(.021f, .013f, .611f), hip, shoulder},
               s * .234f, s * .189f, wool, 11, .116f, a, Traveler);
        m.oval(shoulder, right * (.162f * s), .12f * s, hood, 9, 6, Traveler);
        m.oval(at(0, .114f, 1.564f), Z * (.136f * s), .117f * s, hood, 10, 7,
               Traveler);
        m.tube({at(0, .043f, 1.357f), at(0, .035f, 1.524f)}, .171f * s,
               .118f * s, hood, 8, .09f, 0, Traveler);
        for (int side : {-1, 1}) {
          float shift = side > 0 ? .5f : 0;
          float local = phase + shift;
          float swing = ramp(.56f, 1, fract(local));
          float stride = floorf(local) + swing + .28f - shift - offset;
          float l = start + speed * duration * stride;
          float x = path(l) + .092f * side * s;
          V sole = core(x, l);
          float lift = .103f * sinf(pi * swing) * s;
          sole.z += lift;
          V heel = sole + Z * (.045f * s);
          V knee = mix(heel, hip, .51f) + fwd * (.082f + lift);
          m.oval(heel + fwd * (.029f * s), fwd * (.127f * s), .045f * s,
                 rgb(0x3f2613), 8, 4, Traveler);
          m.tube({heel, knee, hip}, .043f * s, .085f * s, wool, 7, .06f, a,
                 Traveler);
          feet.push_back(sole);
          if (swing == 0 || swing == 1)
            worstGap = max(worstGap, abs(sole.z - land.ground(x, l)));
          V arm = shoulder + right * (.152f * side * s);
          V elbow = at(.233f * side, -.053f + .079f * side * cosf(a), 1.103f);
          V hand = at(.211f * side, .135f * side * cosf(a) + .126f, .882f);
          if (row % 5 == 0 && side == 1) {
            float staffPhase =
                floorf(phase) + ramp(.59f, 1, fract(phase)) + .28f - offset;
            float staffY = start + speed * duration * staffPhase + .319f;
            V end = core(path(staffY) + .321f * s, staffY);
            end.z += lift;
            hand = mix(end, hand, .5f);
            hand.z = p.z + .98f * s;
            m.stick(end, hand + (hand - end) * .423f, .019f, .015f, wool, 6,
                    Traveler);
          }
          m.tube({arm, elbow, hand}, .092f * s, .051f * s, wool, 8, .06f, a,
                 Traveler);
        }
        if ((!row || g() < .68f) && height > 1.42f) {
          V bag = at(.083f, -.178f, 1.162f);
          V c = mix(rgb(0x775136), rgb(0xac8056), g());
          m.oval(bag, Z * (.268f * s), .182f * s, c, 11, 7, Luggage);
          m.oval(bag + Z * (.17f * s), right * (.285f * s), .11f * s, hood, 10,
                 5, Luggage);
          for (int j : {-1, 1})
            m.oval(bag + Z * (.17f * s) + right * (j * .14f * s),
                   right * (.015f * s), .101f * s, wool, 9, 5, Luggage);
        }
      }
    }
  }
};
