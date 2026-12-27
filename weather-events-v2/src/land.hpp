#pragma once
#include "deck.hpp"
// Local axes are east, forward, up. Every length is in metres.
struct Camera {
  V eye, look;
  float lens;
};
constexpr Camera cameras[] = {
    {{0, -13, 2.64f}, {0, 0, 1.81f}, 29}, {{0, -9.12f, 1.76f}, {0, 12, 2.89f}, 29},
    {{0, -8, 2.75f}, {0, 1, 1.56f}, 29},  {{0, -9, 4.39f}, {0, 31, 1.26f}, 29},
    {{0, -9, 1.44f}, {0, 15, 5.64f}, 25}, {{0, -11, 2.23f}, {0, 10, 5.91f}, 25}};

struct Visitor {
  int scene, style;
  float x, y, azimuth, height;
  int robe, accent;
};
const Visitor guests[] = {{2, 0, 2.04f, -1.4f, 26, 1.72f, 0xa34727, 0xf4d89b},
                          {2, 1, -3.23f, -.56f, -55, 1.59f, 0x586e83, 0xa1643b},
                          {3, 2, -2.53f, -.23f, -39, 1.81f, 0x287785, 0xd3b080},
                          {3, 3, 3.45f, 1.44f, 38, 1.63f, 0xb8814b, 0x845448},
                          {5, 4, -2.66f, -.85f, -30, 1.76f, 0xd29452, 0xffe4ad},
                          {5, 5, -2.20f, 9.20f, 102, 1.68f, 0x663950, 0xada68e}};
V colour(int a, int b, float w) { return mix(rgb(a), rgb(b), sat(w)); }
float gauss(float x) { return expf(-sq(x)); }
void face(Mesh &m, V a, V b, V c, V d, V col, int mat = Stone) {
  V n = unit(cross(b - a, c - a));
  int off = m.put(a, n, col);
  m.put(b, n, col);
  m.put(c, n, col);
  m.put(d, n, col);
  m.quad(off, off + 1, off + 2, off + 3, mat);
}
// A shallow chamfer catches light even on the shaded edges of limestone blocks.
void block(Mesh &m, V p, V size, V col, float angle = 0, float cut = .024f, int mat = Stone) {
  V r = ray(angle), s = cross(Z, r);
  float a = size.x * .5f, b = size.y * .5f, c = size.z * .5f,
        k = min(cut, min({a, b, c}) * .57f);
  V x = r * a, y = s * b, u = r * (a - k), v = s * (b - k);
  V q[] = {x + v, u + y, y - u, v - x, -v - x, -u - y, u - y, x - v}, h = Z * (c - k);
  for (int j = 0; j < 8; j++) {
    V A = q[j], B = q[(j + 1) % 8];
    face(m, p + A - h, p + B - h, p + B + h, p + A + h, col, mat);
    for (int i : {-1, 1}) {
      V U = Z * (i * c),
        M = r * ((dot(A, r) > 0 ? 1 : -1) * (a - k)) + s * ((dot(A, s) > 0 ? 1 : -1) * (b - k));
      V N = r * ((dot(B, r) > 0 ? 1 : -1) * (a - k)) + s * ((dot(B, s) > 0 ? 1 : -1) * (b - k));
      face(m, p + A + h * i, p + B + h * i, p + N + U, p + M + U, j % 2 ? col * 1.03f : col,
           mat);
    }
  }
  for (int i : {-1, 1}) {
    V o = p + Z * (i * c);
    face(m, o - u - v, o + u - v, o + u + v, o - u + v, col, mat);
  }
}
void rock(Mesh &m, V p, V scale, V col, RNG &g, int N = 6) {
  vector<V> bottom(N), middle(N), top(N);
  float a = g.angle();
  for (int i = 0; i < N; i++) {
    V q = ray(a + tau * (i + g(-.15f, .15f)) / N);
    bottom[i] = p + (q * g(.63f, 1.1f) - Z * .78f) * scale;
    middle[i] = p + (q * g(.84f, 1.13f) + Z * g(-.23f, .44f)) * scale;
    top[i] = p + (q * g(.34f, .89f) + Z * g(.67f, 1.12f)) * scale;
  }
  for (int i = 0; i < N; i++) {
    int j = (i + 1) % N;
    face(m, bottom[i], bottom[j], middle[j], middle[i], col * .79f);
    face(m, middle[i], middle[j], top[j], top[i], col * g(.78f, 1.11f));
    face(m, top[i], top[j], p + Z * scale.z, p + Z * scale.z, col);
    face(m, bottom[i], bottom[j], p - Z * (.78f * scale.z), p - Z * (.78f * scale.z), col);
  }
}
void traveller(Mesh &m, V p, V wrap, V mantle, float t, float scale = 1, float heading = 0,
               int style = 0) {
  V x = ray(heading), y = cross(Z, x);
  const float lean[] = {.04f, -.035f, .142f, -.067f, .115f, .022f};
  const float stride[] = {.072f, -.039f, .175f, -.095f, -.132f, .022f};
  V skin = colour(0x925437, 0xd7915b, style * .153f),
    hair = colour(0x312021, 0x79503b, .13f * style);
  auto pt = [&](float a, float b, float c) {
    return p + (x * a + y * (b + lean[style] * ramp(.71f, 1.62f, c)) + Z * c) * scale;
  };
  auto pt2 = [&](V q) { return pt(q.x, q.y, q.z); };
  for (int i : {-1, 1}) {
    float k = stride[style] * i;
    auto foot = pt(i * .103f, k, .051f);
    m.oval(foot + y * (.039f * scale), y * (.143f * scale), .051f * scale, rgb(0x472d1f), 12,
           8);
    m.tube(
        {foot,
         pt(.095f * i, (style == 2 || style == 4 ? k * .46f + .032f : k * .6f + .049f), .46f),
         pt(.083f * i, 0, .81f)},
        .042f * scale, (style == 2 || style == 4 ? .056f : .078f) * scale, skin, 11);
  }
  // Separate nape, jaw, hairline and brow. The scarf lies around the crown.
  auto bulb = [&](float a, float b, float c, float h, float r, V col) {
    m.oval(pt(a, b, c), Z * (h * scale), r * scale, col, 22, 14);
  };
  m.stick(pt(0, 0, 1.294f), pt(0, .017f, 1.53f), .083f * scale, .058f * scale, skin, 19);
  bulb(0, .024f, 1.562f, .131f, .093f, skin);
  bulb(0, .044f, 1.51f, .072f, .07f, skin);
  bulb(0, .111f, 1.545f, .033f, .021f, skin);
  bulb(0, -.003f, 1.60f, .10f, .104f, hair);
  for (int i : {-1, 1})
    bulb(.09f * i, .021f, 1.546f, .034f, .018f, skin);
  if (style != 3 && style != 1) {
    for (int j = 0; j < 3; j++)
      m.stick(pt(0, .004f, 1.583f + .021f * j), pt(0, .002f, 1.606f + .021f * j),
              (.108f + .003f * j) * scale, (.112f - .003f * j) * scale,
              wrap * (.82f + j * .088f), 24);
    if (style == 4 || style == 0)
      m.tube({pt(.074f, -.091f, 1.603f), pt(.106f, -.133f, 1.502f),
              pt(.12f + .019f * sinf(t * 3), -.167f, 1.276f)},
             .037f * scale, .03f * scale, wrap, 8, .14f);
  }
  // Circumferences follow ankles, hips, belt and shoulders; the hem is free.
  const float heights[] = {0, .28f, .54f, .69f, .74f, .90f, .966f, 1};
  const float widths[] = {.247f, .192f, .177f, .138f, .152f, .205f, .195f, .073f};
  const float radii[] = {.195f, .165f, .136f, .116f, .124f, .138f, .117f, .084f};
  patch(m, 52, 56, Fabric, [&](float u, float v) {
    int k = 1;
    while (k < 7 && v > heights[k])
      ++k;
    float w = smooth((v - heights[k - 1]) / (heights[k] - heights[k - 1]));
    auto interp = [&](const float *a) { return mix(a[k - 1], a[k], w); };
    float a = u * tau, lower = style == 2 ? .32f : style == 1 ? .105f : .167f;
    float pleat = .044f * sinf(15 * a + v * 2) + .053f * cosf(9 * a - v * 6) +
                  .037f * sinf(19 * a + .6f * cosf(a * 3));
    float tail = sq(1 - v), fold = 1 + pleat * (.28f + 1.7f * tail);
    float h = mix(lower, 1.397f, v) + tail * (.027f * sinf(a * 5 + style) + .031f * cosf(a));
    float swing = tail * (.037f * sinf(t * 2 + style + v * 3) + .08f * (style == 4));
    V col = mantle;
    if ((v < .055f) || (v > .68f && v < .736f) || v > .974f || fabsf(cosf(a + .37f)) < .062f)
      col = wrap * (v > .68f && v < .736f ? .57f : 1);
    V q = pt(fold * interp(widths) * cosf(a) + swing,
             fold * interp(radii) * sinf(a) + stride[style] * cosf(a) * tail, h);
    return Vertex{q, {}, col * (.96f + pleat * 1.2f), 0};
  });
  V elbows[6][2] = {{{-.29f, -.06f, 1.01f}, {.242f, .032f, 1.007f}},
                    {{-.225f, .063f, .974f}, {.287f, .189f, 1.096f}},
                    {{-.36f, -.074f, 1.071f}, {.373f, .062f, 1.119f}},
                    {{-.246f, .187f, 1.094f}, {.268f, .134f, 1.158f}},
                    {{-.315f, .029f, 1.131f}, {.338f, .155f, 1.347f}},
                    {{-.296f, .11f, 1.099f}, {.226f, .011f, .953f}}};
  V hands[6][2] = {{{-.391f, .156f, 1.112f}, {.215f, .156f, .789f}},
                   {{-.062f, .23f, 1.14f}, {.08f, .26f, 1.285f}},
                   {{-.53f, .076f, .955f}, {.496f, .175f, 1.32f}},
                   {{-.061f, .222f, 1.32f}, {.082f, .146f, 1.474f}},
                   {{-.482f, .218f, 1.03f}, {.104f, .151f, 1.571f}},
                   {{-.334f, .309f, 1.29f}, {.24f, .192f, .77f}}};
  for (int i : {-1, 1}) {
    int j = (i + 1) / 2;
    V elbow = pt2(elbows[style][j]), hand = pt2(hands[style][j]),
      wrist = mix(elbow, hand, .79f);
    m.tube({pt(.091f * i, 0, 1.31f), pt(.188f * i, 0, 1.263f), elbow, wrist}, .092f * scale,
           .056f * scale, mantle, 15, .102f);
    m.stick(mix(elbow, wrist, .82f), wrist, .063f * scale, .058f * scale, wrap, 13);
    m.stick(wrist, hand, .038f * scale, .032f * scale, skin, 12);
    m.oval(hand, unit(hand - wrist) * (.067f * scale), .04f * scale, skin, 12, 9);
    if (!j && (style == 0 || style == 5)) {
      m.tube({pt(-.456f, .157f, 0), hand, hand + Z * .31f, hand + Z * .37f + x * .021f},
             .017f * scale, .025f * scale, rgb(0x593524), 9, .072f);
    }
  }
}
void cypress(Mesh &m, V p, float size, RNG &g, bool snowy = false) {
  m.stick(p, p + Z * size, .043f * size, .006f * size, rgb(0x583922));
  for (int i = 0; i < 37; i++) {
    float v = (i + .35f) / 37, r = (.14f + .027f * g()) * (1 - v);
    V a = ray(i * golden), o = p + Z * (size * (.145f + .86f * v));
    V b = o + a * (size * r) + Z * (size * (snowy ? -.084f : .092f));
    V green = colour(0x132524, 0x657039, g() * .76f);
    if (snowy) {
      m.stick(o, b, .014f * size, .003f * size, green);
      for (int j = 0; j < 4; j++) {
        V q = mix(o, b, (j + .46f) / 4) + g.disk(.026f * size);
        m.oval(q, a * size * (.036f + r * .22f), size * (.012f + .127f * r), green, 7, 4);
        for (int k = 0; k < 17; k++) {
          V twig = q + g.jitter(.038f * size);
          V d = unit(a + g.jitter(.72f) - Z * .62f);
          m.stick(twig, twig + d * .071f * size, size * g(.003f, .0085f), .0001f, green, 4);
        }
        m.oval(q + Z * (size * (.029f + .145f * r)), a * size * (.042f + r * .28f),
               size * (.012f + .12f * r), rgb(0xecf3ff) * g(.7f, 1.f), 6, 3);
      }
    } else
      m.oval(mix(o, b, .43f), Z * (size * (.06f + r * .69f)), size * (.011f + .31f * r), green,
             6, 4);
  }
}
void forkTree(Mesh &m, V p, V axis, float r, RNG &g, int level, bool bare) {
  V b = p + axis + g.jitter(len(axis) * .115f);
  m.tube({p, mix(p, b, .48f) + g.disk(len(axis) * .14f), b}, r, r * .69f, rgb(0x573826), 8,
         .09f);
  if (level == 0) {
    if (!bare)
      for (int k = 0; k < 13; k++) {
        V cluster = b + g.jitter(.43f);
        V c = colour(0x223019, 0x7c7e41, g());
        for (int l = 0; l < 23; l++) {
          V tip = cluster + g.jitter(.21f);
          m.oval(tip, (ray(g.angle()) + Z * .3f) * g(.048f, .13f), g(.025f, .039f),
                 c * g(.63f, 1.41f), 5, 3);
        }
      }
    return;
  }
  for (int i = 0; i < 3; i++) {
    V d = unit(unit(axis) * .88f + ray(g.angle()) * g(.78f, 1.46f) + Z * g(-.62f, .58f));
    forkTree(m, b, d * (len(axis) * g(.54f, .81f)), r * g(.43f, .71f), g, level - 1, bare);
  }
}
float heightAt(int id, float x, float y) {
  if (id == 2)
    return -18 + .089f * y + 9 * gauss((x + 26) * .018f) * gauss((y - 78) * .021f) +
           5 * fb(x * .031f, y * .032f);
  if (id == 4)
    return -4.3f + 2.44f * fb(x * .13f, y * .11f) + max(0.f, abs(x) - .48f * y - 9) * .36f;
  if (id == 5)
    return ramp(1, 8, y) *
           (1.12f * sinf(.171f * y + .133f * x + 1.65f * fb(x * .07f, y * .04f)) +
            .74f * fb(x * .19f, y * .168f) + .72f * sinf(.481f * y - .17f * x));
  if (id == 6)
    return -1.62f + smooth((abs(x) - 3 - .44f * y) * .33f) * 3.6f * fb(x * .27f, y * .29f);
  return 0;
}
#include "bank.hpp"
void landscape(Mesh &m, int id, bool village = true) {
  RNG g{8131};
  if (id == 2 || id >= 4)
    patch(m, 187, 164, Sand, [&](float u, float v) {
      float y = -12 + v * v * 220, x = (u - .5f) * (34 + v * v * 355), z = heightAt(id, x, y);
      V a = id == 5   ? colour(0xc3864c, 0xf0bd79, fb(.06f * x, .09f * y))
            : id == 6 ? rgb(0xdcedff)
                      : colour(0x5d6430, 0xbe945c, fb(x * .29f, y * .22f));
      return Vertex{{x, y, z}, {}, a, 0};
    });
  if (id == 2) {
    for (int i = 0; i < 510; i++) {
      float x = g(-71, 51), y = g(23, 137);
      if (x > 10 && y < 91)
        continue;
      float z = heightAt(id, x, y);
      V p{x, y, z}, sz{g(3.1f, 7), g(3, 6), g(2.1f, 6.1f)};
      if (i % 4 == 0) {
        cypress(m, p - Z, g(4.8f, 11), g);
        continue;
      }
      V col = colour(0xb58960, 0xffe8bf, g());
      block(m, p + Z * (sz.z * .5f - .81f), sz + Z * 1.61f, col);
      block(m, p + Z * sz.z, V{sz.x + .33f, sz.y + .33f, .22f}, col * .72f);
      for (int k = -1; k <= 1; k++)
        block(m, p + V{k * sz.x * .28f, -sz.y * .5f, sz.z - 1.5f}, {.59f, .19f, 1.04f},
              rgb(0x46322a));
      if (i % 3 == 0)
        block(m, p + Z * (sz.z + .9f), {2.4f, 2.3f, 1.91f}, col);
    }
    for (int i = -7; i < 8; i++) {
      V col = colour(0xb5926a, 0xe3ca9c, g());
      block(m, V{i * 1.23f, 6, -1}, {1.226f, 15, 1.84f}, col);
      block(m, V{i * 1.23f, 1, .177f}, {1.225f, .48f, .42f}, col);
      block(m, V{i * 1.23f, 1, .432f}, {1.225f, .57f, .11f}, col);
    }
    block(m, {0, -3.95f, -.55f}, {14, 10, 1.1f}, rgb(0xc9ac85));
    for (int j = 0; j < 5; j++)
      cypress(m, V{g(-14, -8), g(7, 21), -9}, g(9.5f, 18), g);
    forkTree(m, {-5.22f, -.73f, -.2f}, {.42f, 0, 2.39f}, .241f, g, 3, false);
  }
  if (id == 3) {
    for (int i = -6; i < 6; i++)
      for (int j = -6; j < 6; j++) {
        if (i >= -1 && i < 1)
          continue;
        block(m, {(i + .5f) * 1.17f, j * .883f, -.32f}, {1.165f, .88f, .64f},
              colour(0xb59068, 0xe8c39a, g()));
      }
    for (int j = 0; j < 2; j++) {
      V o = {-4.36f - j * 1.81f, 1.29f + j * 2, 0};
      block(m, o + Z * .179f, {1.35f, 1.35f, .358f}, rgb(0xc79d78));
      for (int i = 0; i < 12; i++)
        m.stick(o + Z * (.36f + i * .49f), o + Z * (.845f + i * .49f), .484f - .01f * i,
                .476f - .01f * i, colour(0xcfa981, 0xf7d7a6, g()), 20, Stone);
    }
    for (int i = 0; i < 38; i++) {
      V p{g(-12, 12), g(6, 12), g(-1, 2)};
      if (abs(p.x) < 2.6f)
        continue;
      rock(m, p, {g(.9f, 2.4f), g(1.34f, 3), g(1, 5.95f)}, colour(0x966344, 0xd0a87c, g()), g);
    }
    block(m, {0, 2, -4.03f}, {10, 22, 1.5f}, rgb(0x302118));
  }
  if (id == 4) {
    forkTree(m, {-3.85f, .96f, -1.71f}, {.317f, .24f, 3.71f}, .257f, g, 5, true);
    forkTree(m, {-11, 16, -1}, {-.85f, 0, 3.98f}, .3f, g, 5, true);
    for (int j = 0; j < 9; j++) {
      V o{5.59f - .269f * j, 10.45f - 1.091f * j, .174f * (8 - j)};
      block(m, o, {4.19f, 1.1f, .789f + (8 - j) * .349f}, colour(0x94816b, 0xd5b894, g()));
    }
    for (int i = 0; i < 16; i++) {
      V o = {g(2.9f, 6), g(2, 4), g(-.28f, .53f)};
      rock(m, o, {.67f, 1, .98f}, rgb(0xae8f69), g);
    }
  }
  if (id == 6)
    for (int j = 0; j < 145; j++) {
      float y = g(-3.5f, 43.8f), x = (3.72f + y * .52f + g(.0f, 2.7f)) * (j % 2 ? 1 : -1);
      V p{x, y, heightAt(id, x, y)};
      if (j % 3 == 0)
        cypress(m, p - Z * .53f, g(3.13f, 6.6f), g, true);
      else
        rock(m, p - Z * .51f, {1.97f, 2, 1.1f}, rgb(0xd1e2ed), g);
    }
  if (id == 4 && village)
    quay(m);
  // Three receding mountain chains with relief and altitude-dependent snow.
  for (int j = 0; j < 3; j++) {
    patch(m, 379, 71, Stone, [&](float u, float v) {
      float y = 201 + 114 * j + v * 122, x = (u - .5f) * y * 2.29f;
      float a = fb(.011f * x, .015f * y + j * 5), b = fb(.058f * x, .072f * y + 8 * j),
            c = fb(.43f * x, .21f * y);
      float k = id == 1 ? .053f : id == 6 ? .35f : id == 5 ? .085f : id == 2 ? .069f : .115f;
      float h = (.12f + 1.41f * a + .42f * b + .091f * c) * k * (.31f + .95f * abs(u - .523f));
      h += k * (.72f * abs(sin(x * .009f + 1.2f * j)) - .26f);
      float z = -11 + (h * y + 6) * powf(max(0.f, sin(v * pi)), 1.24f);
      if (v >= 1)
        z = -14;
      V col = id == 5 ? rgb(0xbb784b) : colour(0x334440, 0x937759, b);
      if (id == 6) {
        float eroded = fb(.057f * x + .27f * sin(.14f * y), y * .019f);
        z -= eroded * .072f * y;
        col = colour(0x29354b, 0xc8d8e3,
                     ramp(.162f, .24f, z / y - .19f * b + .19f * c + .39f * (a - eroded)));
      }
      return Vertex{{x, y, z}, {}, col * (.73f + c * .43f), 0};
    });
  }
}
