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
const V visitors[] = {{}, {2.04f, -1.4f, 0}, {-2.53f, -.12f, 0}, {}, {-2.66f, -.85f, 0}, {}};
V colour(int a, int b, float w) {
    return mix(rgb(a), rgb(b), sat(w));
}
float gauss(float x) {
    return expf(-sq(x));
}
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
    float a = size.x * .5f, b = size.y * .5f, c = size.z * .5f, k = min(cut, min({a, b, c}) * .57f);
    V x = r * a, y = s * b, u = r * (a - k), v = s * (b - k);
    V q[] = {x + v, u + y, y - u, v - x, -v - x, -u - y, u - y, x - v}, h = Z * (c - k);
    for (int j = 0; j < 8; j++) {
        V A = q[j], B = q[(j + 1) % 8];
        face(m, p + A - h, p + B - h, p + B + h, p + A + h, col, mat);
        for (int i : {-1, 1}) {
            V U = Z * (i * c),
              M = r * ((dot(A, r) > 0 ? 1 : -1) * (a - k)) + s * ((dot(A, s) > 0 ? 1 : -1) * (b - k));
            V N = r * ((dot(B, r) > 0 ? 1 : -1) * (a - k)) + s * ((dot(B, s) > 0 ? 1 : -1) * (b - k));
            face(m, p + A + h * i, p + B + h * i, p + N + U, p + M + U, j % 2 ? col * 1.03f : col, mat);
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
void traveller(Mesh &m, V p, V wrap, V mantle, float t, float scale = 1, float heading = 0) {
    V x = ray(heading), y = cross(Z, x);
    auto pt = [&](float a, float b, float c) { return p + (x * a + y * b + Z * c) * scale; };
    for (int i : {-1, 1}) {
        m.oval(pt(i * .102f, .03f, .056f), y * (.145f * scale), .056f * scale, rgb(0x433023), 10, 6);
        m.stick(pt(i * .102f, 0, .046f), pt(i * .091f, 0, .5f), .05f * scale, .085f * scale,
                rgb(0x674330), 9);
    }
    for (int layer = 0; layer < 3; layer++) {
        patch(m, 48, 24, Fabric, [&](float u, float v) {
            float a = u * tau;
            float h = layer == 0 ? .086f + 1.296f * v
                      : layer == 1
                          ? .42f + .994f * v + .19f * sin(a + 1.1f) * (1 - v)
                          : 1.17f + .51f * v + (.071f * sin(a + 1.13f) + .021f * sin(a * 6)) * sq(1 - v);
            float w = layer == 0   ? .181f + .11f * sq(1 - v) - .032f * gauss((v - .66f) * 8)
                      : layer == 1 ? .317f - .069f * v - .107f * powf(v, 6)
                                   : .152f + .21f * powf(1 - v, 1.1f) - .114f * powf(v, 13);
            float fold = .063f * sinf(11 * a + h * 3) + .068f * cosf(7 * a - h * 2.4f) +
                         .019f * cosf(19 * a + sin(3 * a) * 1.3f);
            float r = w * (1 + fold * (layer == 2 ? .79f : 1.f));
            float sway = .068f * sq(1 - v) * sin(1.52f * t + 2 * h) + .018f * (layer == 1);
            if (layer == 2)
                sway = .012f * sin(1.5f * t);
            V c = layer == 0 ? wrap : layer == 1 ? mantle : wrap * 1.07f;
            if (layer == 1 && (v < .04f || v > .91f))
                c = c * .63f;
            if (layer == 2 && v < .08f)
                c = c * (.75f + .23f * v);
            return Vertex{pt(r * cos(a) + sway, -.028f + r * (layer == 2 ? .956f : .8f) * sin(a), h),
                          {},
                          c * (.93f + fold * 1.7f),
                          0};
        });
    }
    m.oval(pt(0, .008f, 1.535f), Z * (.165f * scale), .136f * scale, wrap, 24, 16);
    V hand = pt(-.383f, .162f, 1.02f);
    m.tube({pt(-.16f, 0, 1.29f), pt(-.278f, -.062f, .955f), hand}, .107f * scale, .068f * scale, mantle,
           12, .08f);
    m.oval(hand, Z * (.068f * scale), .055f * scale, rgb(0x985c39));
    m.tube({pt(-.433f, .08f, 0), hand, pt(-.35f, .194f, 1.365f), pt(-.381f, .221f, 1.48f)}, .019f * scale,
           .024f * scale, rgb(0x653c25), 7, .05f);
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
            m.oval(mix(o, b, .43f), Z * (size * (.06f + r * .69f)), size * (.011f + .31f * r), green, 6,
                   4);
    }
}
void forkTree(Mesh &m, V p, V axis, float r, RNG &g, int level, bool bare) {
    V b = p + axis + g.jitter(len(axis) * .115f);
    m.tube({p, mix(p, b, .48f) + g.disk(len(axis) * .14f), b}, r, r * .69f, rgb(0x573826), 8, .09f);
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
        return ramp(1, 8, y) * (1.12f * sinf(.171f * y + .133f * x + 1.65f * fb(x * .07f, y * .04f)) +
                                .74f * fb(x * .19f, y * .168f) + .72f * sinf(.481f * y - .17f * x));
    if (id == 6)
        return -1.62f + smooth((abs(x) - 3 - .44f * y) * .33f) * 3.6f * fb(x * .27f, y * .29f);
    return 0;
}
void landscape(Mesh &m, int id) {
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
