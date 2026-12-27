// RGB24, 960x540 at 24 fps. Count per-pixel luminance reversals, then scan
// every possible placement of the comparison rectangle (summed row strips).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int W = 960, H = 540, P = W * H, N = 192, DX = 320, DY = 240;
struct State {
    float y, extreme, lo, hi, u, v;
    int8_t sign;
    bool red;
    uint32_t changes;
};
static State states[P];
static uint8_t pixels[3 * P], prevRGB[3 * P], mask[4][P];
float lut[256];
int max_area(const uint8_t *p, int n) {
    if (!n)
        return 0;
    int hi = 0, col[W] = {};
    for (int y = 0; y < H; y++) {
        int row = 0;
        for (int x = 0; x < W; x++) {
            int i = y * W + x;
            col[x] += int(p[i]) - (y >= DY ? p[i - W * DY] : 0);
            row += col[x] - (x >= DX ? col[x - DX] : 0);
            hi = max(hi, row);
        }
    }
    return hi;
}
int main() {
    for (int j = 0; j < 256; j++) {
        float c = j / 255.f;
        lut[j] = c <= .04045f ? c / 12.92f : powf((c + .055f) / 1.055f, 2.4f);
    }
    puts(
        "frame,mean_y,mean_diff_rgb,mean_diff_y,max_reversal_px,max_red_px,max_fast_px,max_saturated_px");
    for (int k = 0; k < N; k++) {
        if (fread(pixels, 1, 3 * P, stdin) != 3 * P)
            return 2;
        double mean = 0, delta = 0;
        int64_t rgb = 0;
        int total[4] = {};
        for (int i = 0; i < P; i++) {
            State &s = states[i];
            int j = 3 * i;
            float r = lut[pixels[j]], g = lut[pixels[j + 1]], b = lut[pixels[j + 2]];
            float x = .4124564f * r + .3575761f * g + .1804375f * b;
            float y = .2126f * r + .7152f * g + .0722f * b;
            float z = .0193339f * r + .119192f * g + .9503041f * b;
            float d = max(1.e-12f, x + 15 * y + 3 * z);
            float u = 4 * x / d, v = 9 * y / d;
            bool red = r > 0 && r >= .8f * (r + g + b);
            if (!k)
                s = {y, y, y, y, u, v, 0, red, 0};
            mean += y;
            delta += abs(y - s.y);
            for (int a = j; a < j + 3; a++) {
                if (k)
                    rgb += abs(int(pixels[a]) - prevRGB[a]);
                prevRGB[a] = pixels[a];
            }
            // Hysteretic extrema include multi-frame ramps. Count overlapping
            // pairs on every reversal, even when adjacent pairs share a half.
            bool reversal = false;
            int sign = s.sign;
            if (!sign) {
                s.lo = min(y, s.lo);
                s.hi = max(y, s.hi);
                if (y >= s.lo + .1f && s.lo < .8f)
                    sign = 1;
                if (y <= s.hi - .1f && y < .8f)
                    sign = -1;
            } else if (sign == 1) {
                s.extreme = max(s.extreme, y);
                if (y <= s.extreme - .1f && y < .8f)
                    sign = -1;
            } else {
                s.extreme = min(s.extreme, y);
                if (y >= s.extreme + .1f && s.extreme < .8f)
                    sign = 1;
            }
            if (sign != s.sign) {
                reversal = s.sign != 0;
                s.extreme = y;
                s.sign = sign;
            }
            s.changes = ((s.changes << 1) | reversal) & 0xffffffu;
            // The saturated-area bound also catches slower chromatic changes.
            bool chromatic = (red || s.red) && ((u - s.u) * (u - s.u) + (v - s.v) * (v - s.v) > .04f);
            mask[0][i] = reversal;
            mask[1][i] = chromatic;
            mask[2][i] = __builtin_popcount(s.changes) >= 7;
            mask[3][i] = red;
            for (int j = 0; j < 4; j++)
                total[j] += mask[j][i];
            s.red = red;
            s.y = y;
            s.u = u;
            s.v = v;
        }
        printf("%d,%.8f,%.8f,%.8f", k, mean / P, rgb / (P * 765.), delta / P);
        for (int j = 0; j < 4; j++)
            printf(",%d", max_area(mask[j], total[j]));
        puts("");
    }
    return fgetc(stdin) == EOF ? 0 : 3;
}
