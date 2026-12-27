#include "light.hpp"
#include "plants.hpp"
#include <stdexcept>
struct World {
  RTCDevice dev;
  RTCScene sc;
  Field g;
  Mesh ground, fixed, moving, figure;
  Mesh *groups[4] = {&ground, &fixed, &moving, &figure};
  vector<V> rest, slopes;
  vector<Flower> flowers;
  float feet = 0;
  int id;
  World(int n, float x, float y, int with) : g{n, x, y}, id(n) {
    dev = rtcNewDevice("threads=4");
    sc = rtcNewScene(dev);
    if (n == 2 || n == 3) {
      rtcSetSceneBuildQuality(sc, RTC_BUILD_QUALITY_LOW);
      rtcSetSceneFlags(sc, RTC_SCENE_FLAG_DYNAMIC);
    }
    int nx[] = {975, 420, 228, 530, 880, 1050}, ny[] = {637, 290, 250, 539, 670, 850};
    g.build(ground, nx[n], ny[n]);
    if (n == 4) {
      int width = nx[n] + 1;
      slopes.resize(ground.v.size(), Z);
      for (int j = 1; j < ny[n]; j++)
        for (int i = 1; i < nx[n]; i++) {
          int k = j * width + i;
          auto &v = ground.v;
          slopes[k] = unit(cross(v[k + 1] - v[k - 1], v[k + width] - v[k - width]));
        }
    }
    ground.commit(dev, sc, 0, false);
    rtcCommitScene(sc);
    feet = level(x, y);
    add(g, fixed);
    if (id == 2)
      sprout(moving, .5f);
    if (id == 3) {
      flowers = fieldflowers(g, moving);
      rest = moving.v;
    }
    if (with)
      person(figure, {x, y, feet});
    fixed.commit(dev, sc, 1, false);
    moving.commit(dev, sc, 2, true);
    figure.commit(dev, sc, 3, false);
    rtcCommitScene(sc);
  }
  ~World() {
    rtcReleaseScene(sc);
    rtcReleaseDevice(dev);
  }
  inline bool query(V o, V d, float near, float far, Hit &h, float mask = 0) const {
    RTCRayHit r{};
    r.ray = {o.x, o.y, o.z, near, d.x, d.y, d.z, 0, far, ~0u, 0, 0};
    r.hit.geomID = RTC_INVALID_GEOMETRY_ID;
    rtcIntersect1(sc, &r);
    if (r.hit.geomID == RTC_INVALID_GEOMETRY_ID)
      return false;
    auto &m = *groups[r.hit.geomID];
    auto k = r.hit.primID;
    h.t = r.ray.tfar;
    h.p = o + d * h.t;
    h.k = m.paint[k].kind;
    h.c = m.paint[k].color;
    h.n = unit(V{r.hit.Ng_x, r.hit.Ng_y, r.hit.Ng_z});
    if (dot(h.n, d) > 0)
      h.n = -h.n;
    auto f = m.f[k];
    if (h.k == DUNE) {
      h.n = unit(slopes[f.a] * (1 - r.hit.u - r.hit.v) + slopes[f.b] * r.hit.u +
                 slopes[f.c] * r.hit.v);
    }
    h.attr = m.tag[f.a] * (1 - r.hit.u - r.hit.v) + m.tag[f.b] * r.hit.u + m.tag[f.c] * r.hit.v;
    (void)mask;
    return true;
  }
  inline bool block(V o, V d, float a, float b) const {
    RTCRay r = {o.x, o.y, o.z, a, d.x, d.y, d.z, 0, b, ~0u, 0, 0};
    rtcOccluded1(sc, &r);
    return r.tfar < 0;
  }
  float level(float x, float y) const {
    // Intersect the same piecewise-linear grid, excluding vegetation and the optional figure.

    float nx[] = {975, 420, 228, 530, 880, 1050};
    int w = int(nx[id]) + 1, h = ground.v.size() / w;
    int i = 1, j = 1;
    while (i < w - 1 && ground.v[i].x < x)
      i++;
    while (j < h - 1 && ground.v[w * j].y < y)
      j++;
    V v = ground.v[(j - 1) * w + i - 1], r = ground.v[j * w + i];
    float u = (x - v.x) / (r.x - v.x), b = (y - v.y) / (r.y - v.y);
    return v.z * (1 - max(u, b)) + r.z * min(u, b) +
           (u > b ? ground.v[(j - 1) * w + i].z : ground.v[j * w + i - 1].z) * abs(u - b);
  }
  void step(float t) {
    if (id == 2) {
      Mesh m;
      sprout(m, t);
      if (m.v.size() != moving.v.size())
        throw runtime_error("inconsistent topology");
      copy(m.v.begin(), m.v.end(), moving.v.begin());
    }
    if (id == 3)
      grow(rest, flowers, moving, t);
    if (moving.geom) {
      moving.refit();
      rtcCommitScene(sc);
    }
  }
  V shade(const Air &a, const Hit &h, V d) const {
    V p = h.p, n = h.n, c = h.c;
    float k = 1;

    float e = id == 2 ? .000028f : id == 0 || id == 5 ? .006f : .0015f;
    if (h.k == DIRT || h.k == STONE || h.k == PEBBLE || h.k == DUNE) {
      float scale = id == 2 ? 290 : id == 0 ? .06f : id == 5 ? .08f : id == 1 ? .35f : 2.1f;
      float x = (p.x + .39f * p.z) * scale, y = (p.y + .73f * p.z) * scale;
      float b = fb(x, y, 4), r = ridge(x * 3 + b, y * 3, 3);
      float details = ramp(800, 50, h.t * scale);
      float grain = noise(x * 81, y * 84);
      float v = r * .47f + b * .53f;
      if (h.k == DIRT) {
        if (id == 0 || id == 5) {
          float l = fb(p.x * .0034f, p.y * .0034f, 5);
          float green = ramp(.43f, .92f, n.z + l * .21f + b * .15f) * ramp(710, 190, p.z);
          c = mix(col(0x715c51), mix(col(0x323e30), col(0x888349), l), green);
          c = mix(c, col(0xe3d5b1),
                  ramp(863, 1170, p.z + 132 * l + 79 * r) * ramp(.28f, .85f, n.z));
          c = mix(c, col(0xb89e72), ramp(12, 1, p.z));
        } else if (id == 3)
          c = mix(col(0x966340), col(0xdebf76), b);
        else if (id == 4)
          c = mix(col(0x423d28), col(0x969558), b);
        else
          c = col(0x65513d);
      }
      k = .53f + .93f * v + .39f * details * (grain - .5f);
      if (h.k == PEBBLE || h.k == STONE) {
        k *= 1.f + .06f * sinf(6 * y + 6.7f * b) + .21f * r;
        c = mix(c, col(0x988956), ramp(.55f, .85f, b + .18f * r));
      }
      if (h.k == DUNE) {
        float crest = .24f * sinf(.181f * p.x + .16f * p.y);
        float sand = fb(p.x * .097f - a.u * 2, p.y * .14f + crest, 3);
        c = mix(col(0xcc6531), col(0xffc26d), .42f + .3f * sat(n.z));
        k = .92f + .018f * sinf(2.21f * p.y + .4f * p.x + .7f * b) + .08f * (sand - .5f);
      }
    }
    if (h.k == BARK)
      c = c * (.63f + 1.12f * fb(18 * p.x + 1.3f * p.z, 22 * p.y, 3));
    if (h.k == CASCADE || h.k == FOAM) {
      float t = h.attr;
      float b = fb(p.x * 27.4f, sqrtf(max(0.f, t)) * 11 - a.u * 28.f, 4);
      float v = fb(p.x * 6.3f, p.z * 2.6f + p.y * 1.8f + a.u * 38.f, 3);
      if (h.k == FOAM)
        return c * (.71f + .31f * v);
      return mix(col(0x52828c), c, sat(.011f + .86f * b + .39f * v + .21f * t * t));
    }
    if (h.k == DROP)
      return mix(col(0x518c47), col(0xfffdd2),
                 .33f + .61f * powf(1 - sat(-dot(n, d)), 2) +
                     .74f * powf(sat(dot(n, unit(a.sun - d))), 16));
    V sun = a.sun;
    float lam = sat(dot(n, sun));
    float ambient = .41f + .16f * n.z;
    if (id == 0 || id == 5)
      ambient = .41f + .18f * n.z;
    if (id == 4)
      ambient = .35f + .17f * n.z;
    bool leaf = h.k == LEAF || h.k == GREEN || h.k == PETAL || h.k == STEM;
    if (leaf)
      lam = .21f + .72f * abs(dot(n, sun));
    float direct = (lam > .001f && !block(p + n * e, sun, e, 20000.f)) ? lam : 0.f;
    if (id == 0 || id == 5)
      direct *= .53f + .72f * a.beams(p.x * .00091f, p.y * .00077f, 1);
    if (id == 3 || id == 4)
      direct *= .83f + .55f * a.beams(p.x * .094f, p.y * .031f, .86f);
    if (id == 2) {
      if (h.k == LEAF) {
        c = c * (.83f + .27f * fb(p.x * 1349, p.y * 827, 4));
      }
      ambient *= .61f + .65f * ramp(0, .016f, p.z);
      if (h.k == STEM || h.k == LEAF) {
        ambient += .11f;
        direct += .26f;
      }
    }
    if (leaf)
      ambient += .14f;
    if (h.k == PETAL)
      ambient += .25f;
    V tint = mix(col(0x35548e), col(0xc2c6d6), a.day);
    if (h.k == DUNE) {
      direct = .71f * sat(dot(n, unit(V{-.97f, -.1f, .48f})));
      ambient = .51f;
    }
    if (id == 4 && (h.k == STONE || h.k == DIRT)) {
      // Damp, rough surfaces in the understory receive broad, scattered light.
      float canopy = ramp(5.f, 1.9f, p.z);
      direct *= 1.f - .73f * canopy;
      ambient += .123f * canopy;
    }
    if (id == 4 && h.k == GREEN) {
      ambient += .11f;
      direct *= .37f;
    }
    if (id == 5 && h.k == GREEN) {
      ambient += .29f;
      direct *= .51f;
    }
    if (id == 5 && h.k == DIRT) {
      direct *= .48f + .52f * ramp(3.f, 12.f, p.z);
    }
    if (h.k == GREEN && id == 3)
      ambient += .18f;
    if (h.k == CLOTH || h.k == SKIN)
      ambient += .19f;
    V value = c * k * (tint * ambient + a.light * (direct * mix(.53f, 1.02f, a.day)));
    if (id == 4 && h.k == DUNE) {
      float rate = fb(.14f * p.x - a.u * 3, .42f * p.y - .16f * p.z, 4);
      value = mix(value, col(0xffe1a1), ramp(.32f, .72f, rate) * .36f);
    }
    return value;
  }
  V sample(const Air &a, V eye, V d, bool &sky) const {
    Hit h;
    bool sea = (id == 0 || id == 4 || id == 5) && d.z < -.00001f;
    float t = sea ? -eye.z / d.z : 48000;
    if (t > 48000)
      sea = false;
    if (query(eye, d, .0001f, min(48000.f, t), h)) {
      V c = shade(a, h, d);
      if (id == 4 && h.k == DUNE) {
        float w = fb(h.p.x * .056f - 3 * a.u, h.p.y * .042f + 1.71f * h.p.z, 4);
        float drift = .31f * ramp(.33f, .74f, w) * ramp(.4f, .91f, h.n.z);
        return mix(c, a.horizon, .44f * ramp(72, 550, h.t) + drift);
      }
      return a.air(c, eye, d, h.t);
    }
    if (sea) {
      V p = eye + d * t;
      float freq = id == 4 ? 3.1f : .11f;
      float f = noise(p.x * freq, p.y * freq * 4 - a.u * 2.4f) - .5f;
      if (id == 5)
        f *= .52f;
      V rd = unit(V{d.x + .21f * f, d.y, -d.z + .145f * f});
      V c = a.water(p, d, t);
      if (query(p, rd, .002f, 4100.f, h)) {
        V reflect = (id == 4 ? col(0x2f4b37) : col(0x33475a)) * mix(.41f, .95f, a.day);
        if (h.k == CASCADE || h.k == FOAM)
          reflect = col(0xabc9c5);
        c = mix(c, reflect, ramp(.39f, .03f, -d.z) * ((id == 5 ? .36f : .68f) - .23f * f));
      }
      return a.air(c, eye, d, t);
    }
    sky = true;
    V c = a.sky(d);
    if (id == 0 || id == 4)
      c = a.air(c, eye, d, 12000) * .19f + c * .81f;
    return c;
  }
};
extern "C" World *setup(int id, float x, float y, int person) {
  return new World(id, x, y, person);
}
extern "C" void release(World *w) { delete w; }
extern "C" float terrain(World *w, float x, float y) { return w->level(x, y); }
extern "C" float probe(World *w, float *cam) {
  Lens lens(cam);
  Hit h;
  return w->query(lens.eye, lens.aim, .00001f, 50000, h) ? h.t : 50000;
}
extern "C" int draw(World *w, int width, int height, float *cam, float time, int mode,
                    int samples, float *stars, int count, float *gal, unsigned char *rgb) {
  w->step(time);
  Lens lens(cam);
  Air air(w->id, time, mode, gal);
  float px = 36.f / width;
  vector<float> mask(width * height);
  vector<V> light(width * height);
  static const float xoff[] = {.125f, .625f, .875f, .375f};
  static const float yoff[] = {.375f, .125f, .625f, .875f};
#pragma omp parallel for schedule(dynamic, 4)
  for (int y = 0; y < height; y++)
    for (int x = 0; x < width; x++) {
      V c = {};
      float sky = 0;
      for (int i = 0; i < samples; i++) {
        float s = samples == 1 ? .5f : xoff[i], q = samples == 1 ? .5f : yoff[i];
        V d = lens.ray((x + s - width * .5f) * px, (height * .5f - y - q) * px);
        bool open = false;
        c = c + w->sample(air, lens.eye, d, open);
        sky += open;
      }
      int k = y * width + x;
      mask[k] = sky / samples;
      light[k] = c / float(samples);
    }
  int used = 0;
  if (w->id == 1 && air.day < .01f)
    for (int i = 0; i < count; i++) {
      auto p = stars + 5 * i;
      V d = {p[0], p[1], p[2]};
      float z = dot(d, lens.aim);
      if (d.z <= 0 || z <= 0)
        continue;
      float x = width * .5f + lens.lens * dot(d, lens.right) / (px * z) - .5f;
      float y = height * .5f - lens.lens * dot(d, lens.up) / (px * z) - .5f;
      if (x < 0 || y < 0 || x >= width || y >= height)
        continue;
      float gain = powf(10.f, -.195f * (p[3] - 2.42f)) * (.33f + .67f * ramp(.02f, .23f, d.z));
      V color = mix(col(0xb7d8ff), col(0xffca85), sat((p[4] + .1f) * .62f));
      float s = max(.49f, .00074f * width) * (.91f + .09f * gain);
      int ix = int(x), iy = int(y);
      if (mask[iy * width + ix] > .5f)
        used++;
      int r = ceilf(5 * s);
      for (int b = max(0, iy - r); b <= min(height - 1, iy + r); b++)
        for (int a = max(0, ix - r); a <= min(width - 1, ix + r); a++) {
          int k = b * width + a;
          float rr = (sq(x - a) + sq(y - b)) / sq(s);
          light[k] = light[k] + color * (gain * mask[k] *
                                         (expf(-.5f * rr) + .026f * gain * expf(-.13f * rr)));
        }
    }
#pragma omp parallel for schedule(static)
  for (int y = 0; y < height; y++)
    for (int x = 0; x < width; x++) {
      int k = y * width + x;
      float film = 1.027f - .071f * (sq(2.f * x / width - 1) + sq(2.f * y / height - 1));
      V c = light[k] * film;
      int j = 3 * k;
      for (float q : {c.x, c.y, c.z}) {
        float mapped = q < .82f ? q : 1.f - .18f * expf(-5.55556f * (q - .82f));
        rgb[j++] = static_cast<unsigned char>(sat(mapped) * 255 + .5f);
      }
    }
  return used;
}
// Expose the same figure and light vectors used by the renderer for part-card tests.
extern "C" float sole(World *w, int side) {
  float low = 100.f;
  for (V p : w->figure.v) {
    if ((p.x - w->g.px) * side <= 0 || p.z > w->feet + .092f)
      continue;
    low = min(low, p.z - w->level(p.x, p.y));
  }
  return low;
}
extern "C" float stature(World *w) {
  float z = -1e9f;
  for (V p : w->figure.v)
    z = max(z, p.z - w->feet);
  return z;
}
extern "C" void keylight(World *w, float *out) {
  V d = Air(w->id, 1.f, 0, nullptr).sun;
  out[0] = d.x;
  out[1] = d.y;
  out[2] = d.z;
}
