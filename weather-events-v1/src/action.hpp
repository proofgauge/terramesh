#pragma once
#include "field.hpp"
#include "land.hpp"
// The two banks use the same fracture curve in material coordinates.
float crack(float z) {
    return .4f * sin(1.66f * z) + .48f * (fb(4.27f * z, 16) - .5f) + .12f * (fb(z * 28, 3) - .5f);
}
void fracture(Mesh &m, float split, float slide, float shake) {
    RNG g{1637};
    for (int side : {-1, 1}) {
        float shift = side * .14f * slide;
        for (int j = -7; j < 7; j++) {
            const float length = .883f;
            V col = colour(0xb59068, 0xdeb791, g());
            float delta = (j + .86f) * length;
            float a = smooth((split * 16 - delta - 4) * .3f);
            float off = side * (.129f * split + .14f * a + .018f * shake);
            V b[4];
            for (int k = 0; k <= 32; k++) {
                float y = delta - length * (1.36f - .994f * k / 32);
                float x = (.77f * crack(y * .9f) + .36f) + off;
                float z = -.1f * a + shift * .72f + .024f * shake + (y - delta) * a * .083f;
                V c[] = {V{x, y, z}, V{(1.17f + .012f * slide) * side, y, z + .033f * slide},
                         V{x + .162f * side, y, z - 2.5f}, V{1.25f * side, y, z - .56f}};
                if (k) {
                    face(m, b[0], c[0], c[1], b[1], col);
                    face(m, b[0], c[0], c[2], b[2], col * .51f);
                    face(m, b[1], c[1], c[3], b[3], col * .74f);
                }
                if (!k || k == 32)
                    face(m, c[0], c[1], c[3], c[2], col * .66f);
                copy(c, c + 4, b);
            }
            for (int i = 0; i < 14; i++) {
                float r = g(.003f, .059f) * (.21f + .78f * slide), y = delta - g(.36f, 1.31f) * length;
                V p = {.77f * crack(y * .9f) + .36f + off + side * g(.07f, .53f), y,
                       -.1f * a + shift * .72f + .036f * shake + g(-.03f, .06f)};
                rock(m, p, {r, r * .75f, r * .73f}, col * g(.56f, 1.2f), g, 5);
            }
        }
        auto border = [&](float z) {
            return .58f + crack(z * 1.32f + 2) +
                   side * (.018f + split * (.338f + z * .101f) + .056f * shake);
        };
        for (int j = 0; j < 8; j++) {
            V col = colour(0x916242, 0xc09066, g());
            auto point = [&](float u, float v) {
                float h = (j + v * .996f) * .734f - .14f;
                float x = border(h) + side * u * 5.82f;
                h += .32f * u * sin(x * 1.8f) + .43f * (fb(x * 1.71f, j * .32f) - .5f) * u + .22f * x;
                float y = 4.89f + 1.22f * u + .34f * sin(x * 2.6f) + .46f * fb(2.32f * x, h * 1.31f) +
                          .41f * fb(x * 4.71f, h * .86f);
                y += .14f * gauss(8 * (v - .02f)) + .08f * gauss(7 * (v - .97f));
                return V{x, y, h + shift + .077f * shake};
            };
            patch(m, 87, 13, Stone, [&](float u, float v) {
                return Vertex{point(u, v), {}, col * (1 - .43f * sq(1 - v)), 0};
            });
            patch(m, 8, 13, Stone, [&](float u, float v) {
                V p = point(0, v);
                p.y += 6 * u;
                p.x += side * u * .34f;
                return Vertex{p, {}, col * (.6f - .41f * u), 0};
            });
            for (int e : {0, 1})
                patch(m, 87, 2, Stone, [&](float u, float v) {
                    return Vertex{point(u, e) + Y * (6 * v), {}, col * .78f, 0};
                });
        }
        for (int i = 0; i < 148; i++) {
            float x = g(.83f, 5.81f), z = g(.09f, .63f);
            V p{.59f + side * (x + .46f * split), g(3.11f, 5.85f), z * .41f};
            float r = g(.063f, .611f);
            rock(m, p, {r, r * .89f, r * 1.12f}, colour(0x896247, 0xdcb686, g()), g);
        }
        for (int i = 0; i < 47; i++) {
            float z = g(.7f, 5.2f), age = max(0.f, (slide - g(.14f, .76f)) * 4.12f), s = g(.02f, .19f);
            float h = max(.074f, z - 4.905f * sq(age));
            V p{border(z) + side * g(-.021f, .55f), 5.63f - .997f * age + g(-.27f, .21f), h};
            rock(m, p, {s, s * .8f, s * .773f}, colour(0x825633, 0xbf986e, g()), g);
        }
    }
}
struct Swell {
    float t, wave, level;
    int id;
    Field field;
    Swell(int id, float t, float k, float rise)
        : t(t), wave(k), level(id == 4 ? -.286f + 3.54f * rise : 0), id(id),
          field({id == 1 ? Sea : Lake, 0, 31, 0, 0, 1, 1, .5f, 1.f, 1, 0}) {}
    State query(float x, float y) const {
        float t = this->t * (id == 1 ? .74f : 1.f);
        State state = field.eval(x, y, t * .79f);
        float a = .346f * x + .728f * y + 2.712f * t + .65f * sin(x * .69f + y * .22f + .81f * t);
        float b = -.49f * x + .422f * y + 2.36f * t + .28f * noise(x, 1.53f * y);
        float c = .7f * x + 1.35f * y + t * 3.743f;
        float chop = cos(a) + .29f * cos(2 * a + .12f) + .095f * cos(3 * a + .42f);
        float z = .625f * chop + .286f * cos(b) + .092f * cos(c) + state.z;
        float h = .024f * cos(b) + .034f * sin(.69f * x + .43f * y + .892f * t);
        float foam = sat((chop - .67f + cos(b) * .21f + .27f * sin(c) +
                          .51f * (fb(2 * x - .9f * t, 2 * y + t * 2.2f) - .52f)) *
                         1.98f);
        return {level + h + z * wave, state.u, state.v, wave * foam};
    }
    void mesh(Mesh &m) const {
        patch(m, 248, 184, Water, [&](float u, float v) {
            float y = .78f * expf(5.75f * v) - 11;
            float x = (u - .5f) * (16 + 1.59f * (y + 10));
            State q = query(x, y);
            return Vertex{{x, y, q.z}, {}, field.pigment(), q.foam};
        });
    }
    void ship(Mesh &m) const {
        RNG g{81321};
        bool ark = id == 4;
        float l = ark ? 9.65f : 3.56f, w = ark ? 2.56f : 1.14f, H = ark ? 2.14f : .97f;
        V o = id == 1 ? V{-1.21f + .12f * t, .27f, 0}
              : ark   ? V{10.f - .22f * t, 76, 0}
                      : V{-2.4f + .071f * t, 5.71f, 0};
        V axis = ray(ark ? -.16f : id == 1 ? .55f : -.32f), side = cross(Z, axis);
        auto surface = [&](V d) { return query(o.x + d.x, o.y + d.y).z; };
        float a = surface(axis * 2.31f), b = surface(-axis * 2.31f), c = surface(side),
              d = surface(-side);
        o.z = .233f * (a + b + c + d) + .068f * surface({}) + .142f;
        if (ark)
            o.z += .22f;
        axis = unit(axis + Z * ((a - b) * .214f));
        side = unit(side + Z * ((c - d) * .391f));
        V up = unit(cross(axis, side));
        side = cross(up, axis);
        auto at = [&](float x, float y, float z) { return o + axis * x + side * y + up * z; };
        auto hull = [&](float u, int s, float h) {
            float k = 2 * u - 1;
            float curve = powf(max(.0f, 1 - k * k), ark ? .27f : .84f);
            return at(k * l * (.912f + h * .088f), s * w * curve * (.48f + h * .52f),
                      H * (h * 1.43f - .864f + .56f * powf(abs(k), 3.73f)));
        };
        V oak = rgb(0x6b3723), gold = rgb(0xc98746);
        for (int s : {-1, 1}) {
            for (int j = 0; j < 11; j++) {
                V col = colour(0x482417, 0x945532, g());
                if (j == 9)
                    col = gold;
                patch(m, 48, 2, BARK, [&](float u, float v) {
                    return Vertex{hull(u, s, (j + v) / 11.f), {}, col * (v > .01f ? 1 : .38f), 0};
                });
            }
            vector<V> rail;
            for (int i = 0; i <= 48; i++)
                rail.push_back(hull(i / 48.f, s, 1));
            m.tube(rail, .063f * H, .066f * H, rgb(0xac6839), 8);
            for (int k = 0; k < 23; k++) {
                float u = (k + .5f) / 23;
                m.stick(hull(u, s, .18f) - side * (s * .061f), hull(u, s, 1.02f) - side * (s * .061f),
                        .043f, .051f, oak);
            }
        }
        patch(m, 36, 2, BARK, [&](float u, float v) {
            return Vertex{mix(hull(u, -1, .76f), hull(u, 1, .76f), v), {}, oak, 0};
        });
        if (ark) {
            for (int s : {-1, 1}) {
                V o1 = at(0, 1.59f * s, 1.52f);
                for (int k = -11; k <= 11; k++)
                    m.stick(o1 + axis * (k * .63f), o1 + axis * (k * .63f) + up * 1.41f, .11f, .086f,
                            oak);
                face(m, at(-7.65f, 1.71f * s, 1), at(7.65f, 1.71f * s, 1), at(7.65f, 1.71f * s, 2.24f),
                     at(-7.65f, 1.71f * s, 2.24f), gold, BARK);
                face(m, at(-7.95f, 2.04f * s, 2.77f), at(7.95f, 2.04f * s, 2.77f), at(7.95f, 0, 3.61f),
                     at(-7.95f, 0, 3.61f), oak, BARK);
                face(m, at(s * 7.45f, -1.71f, 1), at(s * 7.45f, 1.71f, 1), at(s * 7.45f, 1.71f, 2.91f),
                     at(s * 7.45f, -1.71f, 2.91f), oak, BARK);
            }
            return;
        }
        for (int k = -2; k <= 2; k++)
            m.stick(hull(.5f + k * .146f, -1, .89f), hull(.5f + k * .146f, 1, .89f), .099f, .099f, oak);
        V rope = rgb(0xddb679), peak = at(.17f, 0, 4.37f);
        m.stick(at(.17f, 0, .08f), peak, .095f, .053f, oak, 11);
        for (int s : {-1, 1}) {
            m.stick(hull(s > 0, 1, 1), peak, .014f, .014f, rope);
            m.stick(hull(.28f + .075f * s, s, 1), peak, .013f, .012f, rope);
        }
        float yaw = .052f * sin(t * 1.25f);
        auto cloth = [&](float u, float v) {
            float sag = sin(pi * u), flutter = wave * .043f * sin(3 * t + 5 * v + 11 * u);
            return at(3.12f * (u - .52f) * (1 - .14f * v) + v * .23f,
                      .12f + .51f * (u - .5f) + yaw + .5f * sag * sin(pi * v) + flutter,
                      3.81f + .81f * (u - .5f) - v * (id == 1 ? 1.08f : 2.33f) -
                          sag * (.086f + .23f * v) + .043f * sin(45 * u + 2.41f * v));
        };
        m.stick(cloth(-.066f, 0), cloth(1.09f, 0), .048f, .043f, oak);
        patch(m, 87, 27, Fabric, [&](float u, float v) {
            V col = rgb(id == 1 ? 0xd6935e : 0xc08c52);
            if (v < .04f || v > .92f || u < .084f || u > .92f)
                col = rgb(0x983c20);
            return Vertex{cloth(u, v), {}, col * (.88f + .084f * noise(71 * u, 7 * v)), 0};
        });
        for (int s : {0, 1})
            m.stick(cloth(s, 1), hull(.12f + .76f * s, -1, 1), .012f, .013f, rope);
        for (int k = 0; k < (id == 1 ? 3 : 1); k++) {
            V p = at(k * 1.25f - 1.35f, .093f, .57f);
            V garment = colour(0x562a1f, 0xc29556, k * .5f);
            m.oval(p + up * .22f, up * .41f, .22f, garment, 12, 7);
            for (int sign : {-1, 1}) {
                V shoulder = p + up * .405f + axis * (.163f * sign);
                V grip = p + axis * (.29f * sign) - side * .29f + up * (k == 1 ? .439f : .097f);
                m.tube({shoulder, shoulder + axis * (.124f * sign) - up * .22f, grip}, .092f, .065f,
                       garment, 8);
            }
            m.oval(p + up * .676f, up * .17f, .15f, rgb(k == 0 ? 0xe8c0a0 : 0x43251b));
        }
    }
};
