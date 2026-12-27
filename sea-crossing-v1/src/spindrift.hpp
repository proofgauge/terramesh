// World-space ballistic sprays. All the drops in a gust keep their initial
// position and velocity through their lifetime. Project against first-hit
// depth.
void Frame::spray(vector<V> &rgb, const vector<float> &depth, int w,
                  int h) const {
  float lens = w * camera.focal;
  auto draw = [&](V p, float radius, V c, float opacity) {
    V q = p - camera.eye;
    float z = dot(q, camera.forward);
    if (z <= 1.2f || p.z <= 0)
      return;
    float f = lens / z;
    float a = w * .5f + dot(q, camera.right) * f,
          b = h * .5f - dot(q, camera.up) * f;
    float size = f * radius;
    float r = min(max(.81f, size), 6.5f);
    float vertical = r * (1 + .75f * sat(8.f / len(q)));
    if (a < -r || b < -vertical || a >= w + r || b >= h + vertical)
      return;
    float lenq = len(q);
    float k = opacity * sat(size * size * 2.1f) * ramp(0, .18f, p.z) *
              ramp(95, 32, lenq);
    int i0 = max(0, int(a - r)), j0 = max(0, int(b - vertical));
    int i1 = min(w, int(a + r) + 1), j1 = min(h, int(b + vertical) + 1);
    for (int j = j0; j < j1; j++)
      for (int i = i0; i < i1; i++) {
        int idx = j * w + i;
        if (depth[idx] < lenq)
          continue;
        float rr = sq((i + .5f - a - (j + .5f - b) * .22f) / r) +
                   sq((j + .5f - b) / vertical);
        if (rr < 1)
          rgb[idx] = mix(rgb[idx], c, k * (1 - rr));
      }
  };
  Tide start = tide;
  RNG g{unsigned(8197313 + 337 * tide.seed)};
  for (int i = 0; i < 4200; i++) {
    int side = (i & 1) ? -1 : 1;
    bool lower = i % 5 <= 1;
    float y = g(-4, 86), life = lower ? g(.39f, .93f) : g(.74f, 1.84f);
    float p = time / life + g(), fraction = fract(p), age = fraction * life;
    RNG s{hash32(10111 * i + int(p) * 913)};
    start.t = time - age;
    float x = start.toe(side, y) +
              side * (lower ? s(-.35f, .72f)
                            : (1.28f + .19f * start.h) * s(.97f, 1.16f));
    if (start.open(y) < .1f) {
      y += 2;
      x = s(-23, 23);
    }
    Datum d = start.sample(x, y);
    float impact = lower ? sat(d.foam * 1.41f + .58f * d.rush)
                         : sat(1.59f * d.crest + d.rush + .42f * d.foam);
    float gain = impact * ramp(0, .15f, fraction) * ramp(1, .61f, fraction);
    if (gain <= .013f || d.z < -.2f)
      continue;
    float push = s(.42f, 2.57f), wind = s(1.28f, 4.27f), lift = s(.68f, 3.43f);
    V light =
        mix(sun.skyfill * 1.47f, sun.gold * .74f, .232f) + V{.2, .22, .25};
    int n = lower ? 22 : 44;
    for (int j = 0; j < n; j++) {
      V a = {x, y, d.z};
      a += s.jitter(.105f) +
           V{-side * (push + s(-.49f, .67f)), -wind + s(-1.15f, 1.15f),
             lift + s(-1.08f, .96f)} *
               age -
           Z * (4.905f * age * age);
      float radius = s(.004f, .026f), alpha = s(.215f, .54f);
      if (j < 6) {
        radius = s(.058f, .171f);
        alpha = .059f;
      }
      draw(a, radius, light, gain * alpha);
    }
  }
}
