#pragma once
#include "land.hpp"
inline V compass(float a) { return X * cosf(a) + Y * sinf(a); }
inline void bush(Mesh &m, V p, float h, Rand &r, int deep, float yaw, float reach, V green) {
  V wood = col(0x584232);
  float am = r(0, .5f);
  V s = p + compass(yaw) * reach + Z * h;
  V k = mix(p, s, .48f) + compass(yaw + 1.73f) * (h * .12f);
  float q = (h + reach) * .055f;
  m.stick(p, k + unit(k - p) * q * .86f, q * 1.18f, q * .76f, wood, BARK, 9);
  m.stick(k - unit(s - k) * q * .83f, s, q * .85f, q * .48f, wood, BARK, 9);
  if (deep) {
    int n = deep == 1 ? 3 : 4;
    for (int i = 0; i < n; i++) {
      float a = i * 6.28f / n + yaw + r(-.5f, .5f);
      float b = (h + reach) * r(.32f, .46f);
      float v = deep > 1 && i == 0 ? .87f : r(.25f, .68f);
      float turn = v * b, side = (1 - v) * b * 1.65f;
      bush(m, mix(k, s, r(.53f, 1)), turn, r, deep - 1, a, side, green);
    }
  } else {
    V tint = green * r(.81f, 1.12f);
    float scale = h + reach;
    for (int a = 0; a < 9; a++) {
      V offset = compass(a * 2.4f + am) * r(.18f, .64f) * scale;
      V u = s + offset + Z * r(-.07f, .3f) * scale;
      m.stick(s, u, .016f * scale, .002f * scale, wood, BARK, 3);
      float b = r(.12f, .39f) * scale;
      m.oval(u, {b, b * .9f, b * .58f}, tint * r(.53f, 1.07f), GREEN, 5, .52f);
      for (int i = 0; i < 9; i++) {
        V v = u + compass(2.4f * i) * (b * .88f) + Z * r(-.24f, .58f) * b;
        V d = (compass(2 * i) + Z * r(-1, 1)) * b * .69f;
        V e = compass(2 * i + 1.57f) * (.38f * b);
        m.patch(v - d, v - e, v + d, v + e, tint * r(.68f, 1.29f), GREEN);
      }
    }
  }
}
inline void meadow(Field g, Mesh &m, int count, int seed) {
  Rand r{uint32_t(seed)};
  float xmax = g.id == 3 ? 26 : 18;
  for (int j = 0; j < count; j++) {
    float y = powf(r(), 1.57f) * xmax;
    float x = (.9f + .97f * y) * r(-1, 1) + .3f;
    if (g.id == 4)
      x = r(-13, 16);
    float e = fb(x * .19f, y * .21f, 3);
    float z = g.z(x, y);
    if (z < .02f && g.id == 4)
      continue;
    if (g.id == 3 && e < .21f)
      continue;
    float h = r(.035f, .31f) * (g.id == 4 ? 1.7f : .79f) * (g.id == 3 ? .68f : 1);
    V a = V{x, y, z - .012f};
    V tint = (g.id == 4 ? mix(col(0x38632e), col(0xbed654), e)
                        : mix(col(0xae762f), col(0x768138), e)) *
             r(.58f, 1.12f);
    for (int k = 0; k < 5; k++) {
      float angle = k * 2.4f + r(-.42f, .42f);
      V d = compass(angle);
      V ra = compass(angle + 1.57f) * r(.006f, .047f) * h;
      V c = a + d * (h * .2f) + Z * h * r(.42f, .9f);
      V b = c + d * (h * .7f) + Z * h * r(-.17f, .55f);
      m.patch(a, c - ra, b, c + ra, tint * (.71f + .09f * k), GREEN);
    }
  }
}
struct Flower {
  int first, end;
  V center;
  float start;
};
inline vector<Flower> fieldflowers(Field g, Mesh &m) {
  Rand r{6754};
  vector<Flower> all;
  for (int k = 0; k < 30500; k++) {
    float y = .27f + powf(r(), 1.22f) * 42;
    float x = r(-1.1f, 1.13f) * (y + .06f);
    float zone = fb(x * .64f + 2.4f, y * .8f, 4);
    float z = g.z(x, y);
    if (zone < r(.18f, .66f) || hypotf(x - g.px, y - g.py) < .3f)
      continue;
    float h = r(.11f, .35f), size = r(.015f, .038f);
    if (y > 8) {
      size *= 1 + .06f * y;
      h += .054f;
    }
    if (y < 1.5f)
      size *= 1.19f;
    float a = r(0, 6.28f);
    V base{x, y, z - .007f}, tip = base + Z * h + compass(a) * (.24f * h);
    float start = sat(.59f - .024f * y + .44f * (zone - .4f) + r(-.16f, .16f)) * .79f;
    int idx = m.v.size();
    V stalk = col(0x799338);
    if (y < 8) {
      V d = X * (size * .051f);
      m.patch(base - d, base + d, tip + d, tip - d, stalk, STEM);
      V mid = mix(tip, base, .6f);
      V off = compass(a + pi * .63f) * .45f * h;
      m.patch(mid, mid + off * .62f + Z * .25f * h, mid + off + Z * .32f * h,
              mid + off * .42f + Z * .038f * h, stalk, STEM);
    }
    float blend = noise(x * .72f + 49, y * .65f) + r(-.13f, .13f);
    V colr = (blend < .28f   ? col(0xf2e8d0)
              : blend < .49f ? col(0xf4b824)
              : blend < .78f ? col(0xe83e24)
                             : col(0x9872db)) *
             r(.89f, 1.18f);
    V n = unit(V{r(-.45f, .45f), r(-1.37f, .22f), 1});
    V right = unit(cross(Y, n)), up = cross(n, right);
    int sides = y > 11 ? 4 : (blend < .49f ? 7 : 5);
    for (int j = 0; j < sides; j++) {
      float t = j * 2 * pi / sides + a;
      V d = (right * cosf(t) + up * sinf(t)) * size, b = cross(n, d) * (.98f * pi / sides);
      V p = tip + d * .64f + n * (size * .09f);
      V end = tip + d * r(.95f, 1.15f) + n * (size * r(.13f, .46f));
      if (y > 7)
        m.patch(tip, p - b, end, p + b, colr, PETAL);
      else {
        V w = end - b * .66f, e = end + b * .66f;
        m.patch(tip, p - b, w, p, colr * .87f, PETAL);
        m.patch(tip, p, e, p + b, colr, PETAL);
        m.patch(p, w, end + d * .18f, e, colr * 1.1f, PETAL);
      }
    }
    if (y < 9)
      m.oval(tip + n * size * .124f, V{.255f, .248f, .2f} * size,
             blend > .46f ? col(0x37222a) : col(0xe58416), HEART, 5, .12f);
    all.push_back({idx, int(m.v.size()), base, start});
  }
  return all;
}
inline void grow(const vector<V> &rest, const vector<Flower> &flow, Mesh &m, float u) {
#pragma omp parallel for schedule(static)
  for (int j = 0; j < (int)flow.size(); j++) {
    auto f = flow[j];
    float t = ramp(f.start, f.start + .202f, u);
    float h = .001f + .999f * t;
    V rot = V{.009f * sinf(10.1f * u + f.center.x * .63f + f.center.y * 1.8f), 0, 0} * t;
    for (int i = f.first; i < f.end; i++)
      m.v[i] = f.center + (rest[i] - f.center) * h + rot * ((rest[i].z - f.center.z) * 3.2f);
  }
}
inline void sprout(Mesh &m, float u) {
  // The radicle remains underground. A bent hypocotyl straightens before the two cotyledons
  // open.
  float grow = ramp(.01f, .82f, u);
  float open = ramp(.3f, .89f, u);
  float h = mix(-.006f, .047f, grow);
  float r = .00047f + .00046f * grow;
  auto axis = [&](float t) {
    return V{.003f * sinf(t * 4.1f) * grow + .002f * t * t + .007f * t * t * (1 - open),
             .001f * t * sinf(5 * t),
             -.003f + (h + .003f) * t - .0085f * (1 - open) * powf(t, 10)};
  };
  for (int i = 0; i < 23; i++) {
    float q = i / 23.f;
    m.stick(axis(q), axis(q + 1 / 23.f), r * (1 - .31f * q), r * (1 - .31f * q),
            mix(col(0xc9df70), col(0x65a334), q), STEM, 12);
  }
  m.oval(axis(1), V{1, 1, 1} * r, col(0x83be37), STEM, 10);
  for (int j = 0; j < 4; ++j) {
    bool fresh = j > 1;
    float k = fresh ? ramp(.67f, 1, u) : ramp(.13f, .73f, u);
    float a = (j % 2 ? 3.32f : .09f) + (fresh ? 1.1f : 0);
    float s = (fresh ? .016f : .027f) * (.035f + .965f * k);
    float angle = (fresh ? .43f : .16f) + 1.337f * (1 - open) + (j % 2 ? .09f : .31f);
    V base = axis(fresh ? 1 : .965f), xn = compass(a), yn = compass(a + 1.570796f);
    auto pos = [&](float t, float v) {
      float width = s * .36f * powf(max(0.f, sinf(t * pi)), .69f) * (.62f + .72f * t) *
                    (1 + .022f * sinf(53 * t));
      float curl = .186f * t * sinf(t * pi) - .132f * t * t * t;
      V p = base + xn * (s * t * cosf(angle)) + Z * (t * s * sinf(angle) + s * curl);
      float fold = sinf(1.4f * (1 - open) + .76f * t);
      return p + yn * (v * width * (.22f + .78f * open)) +
             Z * (width * (v * (-.39f + .126f * j) - .19f * fabsf(v) + fold * v * v * .64f));
    };
    for (int i = 0; i < 32; i++)
      for (int b = -8; b < 8; b++) {
        float t = i / 32.f, v = b / 8.f;
        V c = mix(col(fresh ? 0x94c538 : 0x4bac2b), col(0xc4de40),
                  .32f * t + .24f * v * v + .16f * sinf(4 * t));
        m.patch(pos(t, v), pos(t + 1 / 32.f, v), pos(t + 1 / 32.f, v + .125f),
                pos(t, v + .125f), c, LEAF);
      }
    for (int b : {-1, 1})
      for (int i = 0; i < 7; i++) {
        float t = .119f + i * .105f;
        for (int w = 0; w < 6; w++) {
          auto rib = [&](float f) {
            return pos(t + .158f * powf(f, 1.33f), b * f * .92f) + Z * s * .003f;
          };
          m.stick(rib(w / 6.f), rib((w + 1) / 6.f), s * .0021f, s * .0017f, col(0xbadf63), STEM,
                  4);
        }
      }
    for (int i = 0; i < 23; i++)
      m.stick(pos(i / 23.f, 0), pos((i + 1) / 23.f, 0), s * .007f * (1 - i / 28.f),
              s * .007f * (1 - (i + 1) / 28.f), col(0xc3de75), STEM, 5);
    if (j < 2) {
      float bead = s * (j ? .041f : .061f) * ramp(.53f, .91f, u);
      m.oval(pos(.56f, -.27f) + Z * (bead * .62f), V{1, 1, .86f} * bead, col(0xafeaaa), DROP,
             14);
    }
  }
}
inline void canyon(Field g, Mesh &m) {
  Rand r{9951};
  for (int j = 0; j < 110; j++) {
    float x = r(-16, .7f), y = r(12.5f, 19);
    float h = 7 + .36f * (y - 12.5f) + .66f * ridge(x * .38f, y * .23f);
    float w = r(.8f, 2.16f);
    m.oval({x, y, h * .32f}, {w, w * .8f, h * .71f}, col(0x665548) * r(.7f, 1.29f), STONE, 10,
           .1f);
  }
  // Connected sheet behind the 29 faster streams. The curtain widens as it falls.
  for (int i = 0; i <= 48; i++) {
    float t = i / 48.f;
    for (int j = 0; j <= 64; j++) {
      float v = float(j) / 64 - .5f;
      float x = -4.765f + v * (4.56f + .57f * t) + .052f * sinf(14 * t);
      float y = 14.66f - 5.18f * sqrtf(t) - .78f * t + .14f * sinf(v * 21.f);
      float h = (7.69f + noise(x, 1) * 1.55f) * (1 - t);
      int a = m.at({x, y, h}, t);
      if (i && j)
        m.quad(a, a - 1, a - 66, a - 65, mix(col(0x98bfca), col(0xdee6de), noise(v * 18, 3)),
               CASCADE);
    }
  }
  for (int j = 0; j < 29; j++) {
    float x = r(-6.85f, -2.64f);
    float w = r(.019f, .172f);
    float z = 7.57f + noise(x, 1) * 1.51f;
    float d = r(.66f, 2.36f);
    int k = m.v.size();
    for (int i = 0; i <= 48; i++) {
      float t = i / 48.f;
      float y = 14.51f - 5.24f * sqrtf(t) - t * d;
      float a = z * (1 - t);
      float b = w * (1 + .53f * t + .23f * sinf(x + t * 19));
      x += .017f * sinf(13 * t + x * 4);
      m.at({x - b, y, a}, t);
      m.at({x + b, y + .032f, a}, t);
      if (i) {
        int p = k + 2 * i;
        m.quad(p - 2, p - 1, p + 1, p, col(0xeaefe6) * r(.95f, 1.02f), CASCADE);
      }
    }
  }
  for (int j = 0; j < 512; j++) {
    float x = r(-7, -2.63f), y = r(6.8f, 9.26f);
    float w = r(.04f, .33f);
    m.oval({x, y, 0}, {w, w * .8f, w * r(.11f, .41f)}, col(0xc5e6df), FOAM, 7, .34f);
  }
  for (int j = 0; j < 250; j++) {
    float x = r(-13, 10), y = r(.6f, 18);
    float w = r(.14f, 1.25f);
    float z = g.z(x, y);
    if ((x > -7 && x < -2 && y > 5) || hypotf(x - g.px, y - g.py) < 1)
      continue;
    m.oval({x, y, z - .12f}, {w, w * .82f, w * .57f}, col(0x726352) * r(.76f, 1.14f), STONE, 10,
           .21f);
  }
  for (int j = 0; j < 34; j++) {
    float x = r(-18, 5), y = r(.67f, 22);
    if (x > -7.5f && y < 16 && x < 4.2f * y)
      continue;
    if (x > 0)
      continue;
    float h = r(4, 10);
    bush(m, {x, y, g.z(x, y) - .4f}, h, r, 2, r(0, 6.28f), h * r(.06f, .22f), col(0x708a3d));
  }
  for (V p : vector<V>{{-4.17f, 1.05f, 0},
                       {5.8f, -2.83f, 0},
                       {12.37f, -.98f, 0},
                       {-6.31f, 4.27f, 0},
                       {-.027f, 12.97f, 0}}) {
    p.z = g.z(p.x, p.y) - .19f;
    bush(m, p, r(4.3f, 7.6f), r, 3, r(1, 3.15f), r(.61f, 1.51f), col(0x7c942b));
  }
}
inline void add(Field g, Mesh &m) {
  Rand r{78934};
  if (g.id == 0) {
    for (int j = 0; j < 100; j++) {
      float x = r(-62, 41), y = r(-22, 80);
      if (hypotf(x - g.px, y - g.py) < 6.1f)
        continue;
      float s = r(.34f, 2.9f);
      m.oval({x, y, g.z(x, y) - .44f * s}, {s, s * .83f, s * .7f}, col(0x827664), STONE, 9,
             .31f);
    }
  }
  if (g.id == 1) {
    for (int i = -5; i <= 5; i++) {
      float a = 2.74f + i * .175f;
      float x = sinf(a) * r(12, 27), y = cosf(a) * r(12, 27);
      if (i >= -1 && i <= 2)
        continue;
      bush(m, {x, y, g.z(x, y) - .2f}, r(.52f, 2.18f), r, 2, r(0, 6.1f), r(.51f, 1.8f),
           col(0x305832));
    }
    bush(m, {-1.29f, -5, g.z(-1.29f, -5)}, 2.1f, r, 3, 2.87f, 1.23f, col(0x486035));
  }
  if (g.id == 2) {
    for (int i = 0; i < 3500; i++) {
      float x = r(-.115f, .115f), y = r(-.08f, .154f);
      float w = r(.00039f, .0031f);
      if (hypotf(x, y) < .0047f)
        continue;
      m.oval({x, y, g.z(x, y) - w * .1f}, {w, w * .89f, w * .69f},
             mix(col(0x44271b), col(0x996639), r()), PEBBLE, 9, .19f);
    }
    for (int j : {-1, 1}) {
      float x = j * .047f;
      m.oval({x, .003f, -.015f}, {.035f, .051f, .034f}, col(j > 0 ? 0x83786b : 0x655950),
             PEBBLE, 54, .05f);
      for (int k = 0; k < 78; k++) {
        V p = {x + r(-.044f, .044f), r(-.046f, .067f), -.006f};
        if (abs(p.x) < .017f)
          continue;
        float a = r(.004f, .027f);
        m.oval(p, {.66f * a, a, .74f * a}, mix(col(0x383127), col(0x97836e), r()), PEBBLE, 18,
               .073f);
      }
    }
    for (int j = 0; j < 940; j++) {
      float x = r(-.44f, .44f), y = r(.095f, .204f);
      if (abs(x) < .064f)
        continue;
      float h = r(.009f, .056f), s = r(.001f, .004f);
      if (j % 5 == 1 && y < .18f)
        continue;
      V p = {x, y, g.z(x, y) - .02f};
      V lean = compass(j * 3.91f) * .46f * h;
      m.patch(p, p - X * s + Z * h * .56f, p + Z * h + lean, p + X * s + Z * h * .56f,
              col(0x91ab49) * r(.46f, 1.15f), GREEN);
    }
  }
  if (g.id == 3 || g.id == 5) {
    meadow(g, m, 22000, 65);
    for (int i = 0; i < 670; i++) {
      float x = r(-120, 154), y = r(3, 139);
      if (g.id == 3) {
        if (i > 60)
          break;
        y += 33;
      }
      if (g.id == 5 && (g.z(x, y) < .7f || hypotf(x - g.px, y - g.py) < 3))
        continue;
      float q = r(.74f, 3.7f);
      bush(m, {x, y, g.z(x, y) - .54f}, q, r, 1, r(0, 6.28f), q * r(.11f, 1), col(0x657636));
    }
  }
  if (g.id == 4) {
    canyon(g, m);
    meadow(g, m, 12800, 139);
  }
}
