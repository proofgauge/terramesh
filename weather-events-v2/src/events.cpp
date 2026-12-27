#include "action.hpp"
#include "deck.hpp"
#include "land.hpp"
#include "rays.hpp"
#include "front.hpp"

// All animation is evaluated at an absolute time. Scrubbing never advances a RNG.
enum Effect {
  SWELL,
  RAIN,
  SPRAY,
  DARK,
  FRACTURE,
  SLIDE,
  DUST,
  FLOOD,
  SAND,
  COLUMN,
  FLAME,
  SNOW,
  FOG,
  BOW,
  BOLT
};
struct World {
  int id;
  Camera cam;
  V f, r, u;
  Mesh land, objects, water;
  Rays still, moving, liquid;
  vector<V> image;
  vector<float> depth, opacity;
  float band = 1;

  CloudDeck deck;
  DustBank front;
  int w, h;
  float t, focal, wet, gloom, mist, night, dim, veil;
  const float *e;
  V sun, lit, ambient, top, low, air, cloud, shadow;
  World(int i) : id(i), cam(cameras[i - 1]) {
    f = unit(cam.look - cam.eye);
    r = unit(cross(f, Z));
    u = cross(r, f);
    landscape(land, id);
    still.bind(land, false);
  }
  V project(V p) const {
    V a = p - cam.eye;
    float k = focal / max(.001f, dot(a, f));
    return {w * .5f + dot(r, a) * k, h * .5f - dot(u, a) * k, k};
  }
  V direction(float x, float y) const {
    return unit(f * focal + r * (x - w * .5f) + u * (h * .5f - y));
  }
  void prepare(int width, int height, float seconds, const float *parameters) {
    e = parameters;
    t = seconds;
    w = width;
    h = height;
    focal = cam.lens * w / 36;
    image.resize(w * h);
    depth.resize(w * h);
    opacity.assign(w * h, -1);
    wet = e[RAIN];
    mist = e[FOG];
    night = e[FLAME] * .98f;
    dim = e[DARK];
    veil = e[SAND];
    if (id == 5)
      front.advance(e[BOLT + 1], veil);
    gloom = sat(.89f * wet + .63f * mist + .29f * e[SNOW] + .2f * veil);
    deck = {{unsigned(47 + id * 416)}, 0, .45f + .34f * gloom, t, 15 + wet * 25};
    sun = unit(V{-.87f, .19f, .68f});
    if (id == 1 || id == 4)
      sun = unit(V{.338f, .84f, .235f});
    if (id == 4)
      sun = unit(V{-.79f, .75f, .39f});
    if (id == 2)
      sun = unit(V{-.84f, .04f, 1.62f});
    if (id == 6)
      sun = unit(V{.131f, -1, .272f});
    top = colour(0x1b5899, 0x112536, gloom);
    low = colour(id == 6 ? 0xb8d0df : 0xedd8b2, 0x8d9ea0, gloom);
    cloud = colour(0xfff5e4, 0x8296a3, gloom);
    shadow = colour(0x717d92, 0x172633, gloom);
    top = mix(top, rgb(0x13182e), night);
    low = mix(low, rgb(0x914a33), night);
    cloud = mix(cloud, rgb(0x543236), night);
    shadow = mix(shadow, rgb(0x171222), night);
    float D = 1 - .961f * dim;
    lit = V{1.47f, 1.19f, .86f} * (D * (1 - .976f * gloom) * (1 - .994f * night));
    ambient = mix(V{.46f, .54f, .71f}, V{.19f, .278f, .369f}, gloom) * D * (1 - .915f * night);
    air = mix(low, shadow, .33f) * mix(white, V{.06f, .09f, .15f}, dim);
    moving.reset();
    liquid.reset();
    objects = {};
    water = {};
    if (id == 1 || id == 4 || id == 6) {
      Swell waves(id, t, id == 4 ? .044f + .127f * wet : e[SWELL], e[FLOOD]);
      waves.mesh(water);
      if (id != 6)
        waves.ship(objects);
      liquid.bind(water, true);
    } else {
      if (id == 3)
        fracture(objects, e[FRACTURE], e[SLIDE], sin(t * 11.3f) * e[DUST] * (1 - e[SLIDE]));
      for (const Visitor &v : guests) {
        if (v.scene != id)
          continue;
        Contact support{200, {}, {}, {}, 0, -1};
        still.hit({v.x, v.y, 12}, -Z, support);
        traveller(objects, support.p, rgb(v.accent), rgb(v.robe), t, v.height / 1.7f,
                  v.azimuth * pi / 180.f, v.style);
      }
    }
    moving.bind(objects, true);
    if (id == 1 && e[SWELL] > 0) {
      // Project the sea to adjust for the changing angle of the foreground slope.
      // Estimate at a coarse grid; count actual resolved coverage separately.
      float all = 0, white = 0;
      for (int j = 0; j < 81; ++j)
        for (int k = 0; k < 144; ++k) {
          auto a = hit(cam.eye, direction((k + .5f) * w / 144, (j + .5f) * h / 81));
          if (a.mat != Water)
            continue;
          all++;
          V p = a.p;
          float x = p.x * .71f, y = p.y * 2.11f + t * .73f;
          float q = fb(4 * x, 4 * y), b = fb(11 * x - t, 11 * y);
          float lace = fb(4.9f * p.x + .88f * p.y - 1.36f * t, 7.3f * p.y + 1.67f * t);
          white += Swell::trace(p.x, p.y, t, lace, q, b, 1) > 0;
        }
      band = clamp(.137f * all / max(1.f, white), .70f, 1.63f);
    }
  }
  V sky(V d, bool detail) const {
    float z = max(.0f, d.z), mu = sat(dot(sun, d)), glow = 1 / (1 + 48 * (1 - mu));
    V c = mix(low, top, 1 - expf(-7.34f * z));
    c += lit * (.43f * glow + 2.4f * glow * glow + 6 * ramp(.99977f, .999933f, mu));
    if (detail && z > .001f) {
      // Sample the lower cloud deck and the sun-facing gradient.
      V v{d.x, z, d.y}, l{sun.x, sun.z, sun.y};
      float edge = deck.edge(v);
      V p = v * edge - deck.drift();
      p.y = 1.159f;
      float g = deck.puffs(p, 2, -1.6f);
      p += V{.129f * g, .068f * g, -.11f * g};
      float density = deck.puffs(p, 2, -1.6f) + .267f * g - .17f + .874f * gloom;
      float drift = deck.field.fb(d.x * 2 - t * .008f, 11 * z, 5);
      float q = ramp(-.2f, .38f, density + drift * .16f);
      float occlusion = deck.puffs(p + l * .23f, 2, -1.6f) + .39f * gloom;
      float lobe = deck.puffs(p + l * .064f, 1, -1.6f);
      float light =
          sat(.76f - .53f * occlusion + .82f * (density - .84f * lobe) - .71f * density);
      V edgeLight = cloud * (.88f + .41f * glow);
      V cover = mix(shadow, edgeLight, sq(light));
      cover += lit * (.43f * gauss((density - .11f) * 3.13f) * (.69f + .97f * mu));
      c = mix(c, cover, q * ramp(0, .065f, z));
      c = mix(c, shadow, .34f * gloom * (1 + .26f * drift));
    }
    if (dim > 0) {
      V edge = rgb(0xffb15c) * (.69f * gauss((z - .037f) * 19)) *
               (.76f + .24f * noise(19 * d.x, .4f * t));
      c = mix(c, c * V{.021f, .033f, .071f} + edge, dim);
    }
    if (id == 6 && e[BOW] > 0) {
      float angle = acosf(clamp(-dot(d, sun), -1.f, 1.f)) * 180 / pi;
      V arc{gauss((angle - 42.18f) * 1.39f), gauss((angle - 41.24f) * 1.58f),
            gauss((angle - 40.48f) * 1.83f)};
      c = c * (1 + .12f * e[BOW] * ramp(42, 39, angle)) +
          arc * (.53f * e[BOW] * ramp(.041f, .192f, z));
    }
    return c;
  }
  Contact hit(V o, V d, bool all = true) const {
    Contact a{8000, {}, {}, {}, 0, -1};
    still.hit(o, d, a);
    moving.hit(o, d, a);
    if (all)
      liquid.hit(o, d, a);
    return a;
  }
  V solid(Contact a, V d, bool full) const {
    V n = a.n, p = a.p, col = a.color;
    float cosine = sat(dot(n, sun));
    float shade = 1;
    if (full) {
      float freq = a.mat == Stone ? 2.35f : a.mat == BARK ? 6 : 3.36f;
      float x = (p.x + .79f * p.z) * freq, y = (p.y - .78f * p.z) * freq;
      if (p.y > 175) {
        x *= .064f;
        y *= .064f;
      }
      float grain = fb(x, y), sm = fb(x * 9.39f, y * 9.39f);
      float relief = (.69f * grain + .31f * sm - .5f);
      if (a.mat == Stone || a.mat == Sand) {
        col = col * (.972f + relief * .81f + .31f * (sm - .5f));
        cosine = sat(cosine + .31f * relief);
        if (id == 5)
          col = col * (1 + .093f * sin(33 * y + .19f * x + 13 * grain));
      } else
        col = col * (1 + relief * .53f);
      // Uniform four-direction short occlusion around the surface.
      V base = p + n * .009f;
      V tangent = unit(cross(n, abs(n.z) < .8f ? Z : X)), b = cross(n, tangent);
      for (V q : {tangent, -tangent, b, -b}) {
        V dir = unit(n * .62f + q);
        Contact occ{1.78f, {}, {}, {}, 0, -1};
        still.hit(base, dir, occ);
        moving.hit(base, dir, occ);
        shade -= .201f * sq(1 - occ.t / 1.78f);
      }
      if (still.blocks(base, sun) || moving.blocks(base, sun))
        cosine = 0;
      if (p.z < .34f && id == 3)
        shade *= .56f + .44f * ramp(-.3f, .1f, p.z);
    }
    V indirect = ambient * (.38f + .61f * sat(.43f + .57f * n.z)) * shade;
    V c = col * (indirect + lit * cosine);
    c += col * V{.279f, .144f, .06f} * (max(.0f, .55f - .52f * n.z) * shade * lit.x);
    if (id == 5) {
      V flame = V{6, 29, 6} - p;
      float energy = 1587.f / (180 + dot(flame, flame));
      c += col * V{2.31f, .67f, .122f} *
           (e[FLAME] * energy * (.134f + 1.17f * sat(dot(unit(flame), n))) * shade);
    }
    return c;
  }
  V ocean(Contact a, V d, float &mask) const {
    V p = a.p, n = a.n;
    float rip = .042f + (id == 1 ? .034f : .124f) * wet;
    float x = p.x * .71f, y = p.y * 2.11f + t * .73f;
    float q = fb(4 * x, 4 * y), b = fb(11 * x - t, 11 * y);
    n = unit(n + V{q - .48f, b - .53f, 0} * (rip * 2.72f));
    V o = p + n * .026f;
    float mu = sat(-dot(n, d));
    V v = d + n * (2 * mu);
    float fresnel = .034f + .91f * powf(1 - mu, 4.17f);
    Contact ref = hit(o, v, false);
    V env = ref.mat == -1 ? sky(v, false)
                          : mix(solid(ref, v, false), air, 1 - expf(-ref.t * .0049f));
    V base = colour(0x094553, 0x43949a, sat(.44f + p.z * .21f + q - .5f));
    if (id == 4)
      base = colour(0x393f39, 0x988064, .39f * q + .2f);
    if (id == 1)
      env = mix(env, V{.141f, .213f, .231f}, wet * .53f);
    V c = mix(base * (ambient * .89f + lit * .24f), env, fresnel);
    float dotR = sat(dot(v, sun));
    c += lit *
         ((.41f * powf(dotR, 67) + 5.91f * powf(dotR, 490)) * (id == 1 ? 1 - .82f * wet : 1));
    c += V{.016f, .142f, .105f} * (sat(p.z * 1.4f) * e[SWELL] * sat(.29f - dot(d, n)));
    float froth = ramp(.19f, .86f, a.foam + (q - .52f) * 1.15f + (b - .5f) * .82f);
    if (id == 1) {
      // Water pigment only; no shell or displacement on the crest.
      float lace = fb(4.9f * p.x + .88f * p.y - 1.36f * t, 7.3f * p.y + 1.67f * t);
      mask = e[SWELL] * Swell::trace(p.x, p.y, t, lace, q, b, band);
      c = mix(c, V{.63f, .805f, .83f} * (.75f + .38f * lace), mask);
    } else
      c = mix(c, V{.68f, .807f, .87f} * (.51f + .65f * q + .42f * b), froth);
    if (moving.blocks(o, sun) || still.blocks(o, sun))
      c = c * (.77f + .21f * wet);
    return c;
  }
  V media(V c, V d, float depth) const;
  void paintParticles();
  void lights();
  void draw(uint8_t *out, int aa) {
#pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) {
        int index = y * w + x;
        V sum{};
        for (int j = 0; j < aa; j++) {
          V d = direction(x + (j + .5f) / aa, y + (aa == 1 ? .5f : fract(.25f + .5f * j)));
          Contact a = hit(cam.eye, d);
          float mask = 0;
          V color = a.mat < 0        ? sky(d, true)
                    : a.mat == Water ? ocean(a, d, mask)
                                     : solid(a, d, true);
          if (a.mat >= 0) {
            float haze = (id == 6   ? .00177f
                          : id == 2 ? .00365f
                                    : .0044f) +
                         (id == 4 ? .0012f : .0034f) * wet;
            V scattered = air;
            if (dim > 0)
              scattered += rgb(0xeb8141) *
                           (.344f * gauss((d.z - .039f) * 23) * dim * ramp(100, 270, a.t));
            color = mix(color, scattered, 1 - expf(-haze * a.t));
          }
          if (a.mat == Water)
            opacity[index] = max(mask, opacity[index]);
          sum += media(color, d, a.t);
          if (j == 0)
            depth[index] = a.t;
        }
        image[index] = sum / float(aa);
      }
    paintParticles();
    lights();
#pragma omp parallel for
    for (int i = 0; i < w * h; i++) {
      auto encode = [](float x) {
        x = max(0.f, x * 1.19f);
        return uint8_t(.5f + 255 * sat(sqrtf(x * (1 + .133f * x) / (x + .902f))));
      };
      V c = image[i];
      // Keep the warm pedestal visible in dark reds, even after 4:2:0 conversion.
      if (id == 5) {
        float ember = max(0.f, .344f * min(1.48f, c.x) - c.y - c.z);
        c.y += .864f * ember;
        c.z += .136f * ember;
      }
      out[i * 3] = encode(c.x);
      out[i * 3 + 1] = encode(c.y);
      out[i * 3 + 2] = encode(c.z);
    }
  }
};
#include "effects.hpp"
static unique_ptr<World> current;
static void selectWorld(int id) {
  omp_set_num_threads(min(4, omp_get_max_threads()));
  if (!device)
    device = rtcNewDevice("threads=4");
  if (!current || current->id != id)
    current = make_unique<World>(id);
}
extern "C" float render(int id, int w, int h, float t, const float *parameters, uint8_t *out,
                        int aa) {
  selectWorld(id);
  current->prepare(w, h, t, parameters);
  current->draw(out, aa);
  return current->hit(current->cam.eye, current->f).t;
}
extern "C" void camera(int id, float *data) {
  Camera c = cameras[id - 1];
  V q{};
  for (auto &v : guests)
    if (v.scene == id) {
      q = {v.x, v.y, 0};
      break;
    }
  for (float f :
       {c.eye.x, c.eye.y, c.eye.z, c.look.x, c.look.y, c.look.z, c.lens, q.x, q.y, q.z})
    *data++ = f;
}
extern "C" float ground(int id, float x, float y) {
  selectWorld(id);
  Contact support{200, {}, {}, {}, 0, -1};
  current->still.hit({x, y, 12}, -Z, support);
  return support.mat < 0 ? NAN : support.p.z;
}
// Actual sole vertices against the static walkable mesh, excluding the figure.
extern "C" float sole(int id, float x, float y, float yaw, float floor) {
  if (!current || current->id != id)
    return 100;
  Mesh probe;
  traveller(probe, {x, y, floor}, white, white, 0, 1, yaw * pi / 180.f);
  float error = 0;
  int feet = 0;
  for (auto v : probe.v) {
    if (v.p.z > floor + .00001f)
      continue;
    Contact h{5, {}, {}, {}, 0, -1};
    current->still.hit(v.p + Z * .31f, -Z, h);
    error = max(error, abs(h.t - .31f));
    ++feet;
  }
  return feet >= 2 ? error : 100;
}
extern "C" float yaw(int id) {
  for (auto &v : guests)
    if (v.scene == id)
      return v.azimuth;
  return 0;
}

extern "C" void person(int who, float *data) {
  auto v = guests[who];
  for (float f :
       {float(v.scene), v.x, v.y, v.azimuth, v.height, float(v.robe), float(v.accent)})
    *data++ = f;
}

extern "C" void surface(float *data) {
  int water = 0, covered = 0;
  double integral = 0;
  float high = 0;
  for (auto w : current->opacity)
    if (w >= 0) {
      ++water;
      covered += w > 0;
      high = max(high, w);
      integral += w;
    }
  data[0] = float(water);
  data[1] = float(covered);
  data[2] = high;
  data[3] = float(integral);
}
extern "C" float dustAt(float x, float y, float z) {
  V d = V{x, y, z} - current->cam.eye;
  return current->front.sample(d.x / d.y, d.z / d.y, d.y).opacity;
}
