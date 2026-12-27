#pragma once
#include "shape.hpp"
inline float ramp(float l, float h, float t) {
    return smooth((t - l) / (h - l));
}
inline float prn(uint32_t k) {
    k ^= k >> 16;
    k *= 0x7feb352dU;
    k ^= k >> 15;
    k *= 0x846ca68bU;
    k ^= k >> 16;
    return int32_t(k) * (1.f / 2147483648.f);
}
struct CloudNoise {
    uint32_t seed;
    static constexpr uint32_t A = 0x9e3779b1U, B = 0x5f356495U, C = 0x29c58b3bU;
    float pixel(uint32_t x, uint32_t y) const { return prn(x * A + y * B + seed); }
    static float plane(uint32_t k, float u, float v) {
        return mix(mix(prn(k), prn(k + A), u), mix(prn(k + B), prn(k + B + A), u), v);
    }
    float n(float x, float y) const {
        int a = int(floorf(x)), b = int(floorf(y));
        return plane(a * A + b * B + seed, smooth(x - a), smooth(y - b));
    }
    float n(V p) const {
        int a = int(floorf(p.x)), b = int(floorf(p.y)), c = int(floorf(p.z));
        float u = smooth(p.x - a), v = smooth(p.y - b);
        uint32_t k = a * A + b * B + c * C + seed;
        return mix(plane(k, u, v), plane(k + C, u, v), smooth(p.z - c));
    }
    float fb(float x, float y, int layers, float gain = .51f) const {
        float f = 0, amp = 1;
        for (int i = 0; i < layers; i++) {
            f += amp * n(x, y);
            float q = x * 1.57f + y * 1.31f + 18.07f;
            y = y * 1.57f - x * 1.31f - 3.7f;
            x = q;
            amp *= gain;
        }
        return f;
    }
};
struct CloudDeck {
    CloudNoise field;
    int kind; // 0 mixed, 1 cirrus, 2 cumulus, 3 stratus, 4 squall
    float amount, t, wind;
    // Coordinates in cloud height units. The path across the sky approaches
    // a finite distance at the horizon because of the curvature of the Earth.
    float edge(V v) const { return 1.f / sqrtf(.008f + sq(v.y)); }
    V drift() const { return V{.87f, 0, -.49f} * (wind * t * .001f); }
    float puffs(V p, int fine, float cutoff) const {
        V q{p.x * 1.02f, p.y * 1.78f, p.z * 1.02f};
        float total = .78f * field.n(q) + .36f * field.n(q * 2.21f + V{1.95f, .011f * t, 2.03f});
        if (fine > 0 && total > cutoff - .49f) {
            q = q * 4.77f + V{4, .009f * t, -3};
            total += .23f * field.n(q);
            if (fine > 1 && total > cutoff - .255f) {
                q = q * 2.17f + V{.008f * t, 9, 0};
                total += .132f * field.n(q) + .076f * field.n(q * 2.03f) + .043f * field.n(q * 4.29f);
            }
        }
        return total;
    }
    float cloud(V p, int fine) const {
        float a = (p.y - 1.f) * 1.43f;
        if (a < 0 || a > 1)
            return 0;
        float low = kind == 4 ? .25f : .168f;
        float q = .64f - .775f * amount + .55f * sq((a - .31f) * 1.52f);
        if (kind == 4)
            q -= .25f;
        return sat(3.12f * (puffs(p - V{0, 1, 0}, fine, q) - q)) * ramp(0, low, a) * ramp(1, .68f, a);
    }
    float wisps(V p) const {
        float x = p.x * .92f + p.z * .46f, y = p.z * .92f - p.x * .46f;
        float body = field.fb(x * .67f, y * .81f, 4);
        float u = y * 4.8f + .40f * field.fb(x, y, 3) + .44f * sinf(1.51f * x + .023f * t);
        float comb = field.fb(x * 1.04f + .021f * t, u * 1.27f, 5, .57f);
        return sat((body + comb * .41f - .63f + amount * .87f) * .84f);
    }
    float slab(V p) const {
        return sat(.07f + .85f * amount + .36f * field.fb(p.x * 1.4f, p.z * 1.4f, 7) -
                   .28f * fabsf(field.fb(p.x * 4.4f, p.z * 4.4f, 5)));
    }
};
