#pragma once
// Advancing dust bank. Sample the top of overlapping lobes above a common apron.
constexpr float wallHeight = 320;
struct DustSample {
  V tint;
  float opacity;
};
struct DustBank {
  float t, range, scale, power;
  void advance(float clock, float strength) {
    t = clock;
    // Compress distant travel more than the near pass.
    auto ease = [](float x) { return .104f * log1pf(expf(x / .104f)); };
    range =
        max(.31f, expf(7.81f - .59f * t - 2.71f * ease(t - 1.49f) + 2.f * ease(t - 2.46f)) - 7);
    scale = max(range, 26.f);
    power = strength;
  }
  DustSample sample(float x, float y, float depth) const {
    float X = x * range;
    float z = max(0.f, 1.44f + y * range);
    float a = (X + 26 * t) / 164;
    int n = int(floorf(a + .5f));
    float roof = .56f;
    for (int j = n - 1; j <= n + 1; j++) {
      float q = (a - j + .28f * (noise(j * 9, 16) - .5f)) / (.532f + .32f * noise(j * 17, 31));
      float h = .29f + .35f * noise(j * 21, 13);
      roof = max(roof, .47f + h * sqrtf(sat(1 - q * q)));
    }
    float u = x + .041f * t, v = y + .126f * t;
    float curl = fb(6 * u, 5 * v);
    float detail = fb(23 * u + curl, 22 * v + 1.47f * curl);
    roof += .224f * (curl - .5f) + .159f * (detail - .5f);
    float H = roof * wallHeight;
    float top = ramp(H + .071f * H, H - .064f * H, z);
    if (top <= 0)
      return {};
    float billows = fb(u * 3.41f + curl, 4.92f * v + detail * .81f);
    float density = .98f - .66f * sat(z / H);
    float nose = max(
        .15f, range * (.935f + .149f * (curl - .5f) + .091f * (billows - .5f) + .06f * z / H));
    float edge = depth - nose;
    float length = .021f * scale + 1.f;
    float optical = max(0.f, edge) / length * density * (.878f + .32f * detail);
    float alpha = power * top * (1 - expf(-1.27f * optical));
    float light = .091f + .61f * sat(z / H) + .87f * (billows - .435f) + .61f * (curl - .5f) +
                  .38f * (detail - .5f);
    light +=
        .124f * ramp(188, 3, range) + .22f * ramp(-.07f, .43f, y) - .11f * ramp(.15f, .025f, y);
    V tint = colour(0x572613, 0xffc16b, light);
    return {tint, alpha};
  }
};
