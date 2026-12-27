#include "air.hpp"
#include <mutex>
using namespace std;
static unique_ptr<Shoal> beach;
static Rays fixedScene;
static int lastSeed = -1;
static mutex guard;
static void prepare(int seed) {
  if (!device)
    device = rtcNewDevice("threads=4");
  if (seed != lastSeed) {
    fixedScene.reset();
    beach = make_unique<Shoal>(seed);
    fixedScene.bind(beach->m, false);
    lastSeed = seed;
  }
}
struct Frame {
  Tide tide;
  Air sun;
  Lens camera;
  int shot;
  float time;
  Mesh water;
  Procession line;
  Rays waves, people;
  Frame(int id, float seconds, float h, float w, int seed)
      : tide(h, w, (id - 1) * 8 + seconds, seed), sun(tide.t, seed),
        camera(id, seconds, w, h), shot(id), time(tide.t),
        line(tide, *beach, id == 3) {
    tide.surface(water);
    waves.bind(water, true);
    people.bind(line.m, true);
  }
  V ocean(Contact hit, V d) const {
    V p = hit.p, n = hit.n;
    float x = p.x, y = p.y, z = p.z;
    float y1 = y + time * (2.116f - .86f * sun.dawn);
    float crest = hit.color.x, front = hit.color.y, rush = hit.color.z;
    float tangent = 1 - sat(n.z);
    float tumble = z * 1.817f + time * 2.89f;
    float amount = .379f * fb(.63f * x, .463f * y1);
    float bend = fb(x * .48f + 1.29f * amount + tumble * .372f,
                    y1 * .573f + .87f * amount);
    float field = fb(2.115f * x + 1.53f * bend + .81f * tumble,
                     1.762f * y1 + 1.092f * bend);
    float fine = fb(6.7f * x + .672f * tumble + 4.48f * field,
                    6.86f * y1 + 5.61f * bend);
    float fade = 1 - ramp(14, 90, hit.t);
    float grain = fade * noise(24.22f * x + 6 * fine + 4.13f * tumble,
                               23.31f * y1 + 5 * field) +
                  (1 - fade) * .5f;
    float u = 1.49f * (bend - .5f) + .863f * (field - .5f) +
              .347f * (fine - .5f) + .157f * (grain - .5f);
    float v =
        .837f * (fine - .5f) - .576f * (field - .5f) + .814f * (amount - .194f);
    float r = .206f + .13f * sun.gale;
    n = unit(n + V{v * r, u * r, .136f * (fine - .5f)});
    float cloudy = ramp(2.69f, .37f, z + .791f * u) * tide.open(y) *
                   (1 - .926f * tide.closing(y));
    float forward = powf(sat(dot(d, sun.source)), 4);
    float edge = powf(1 - sat(-dot(d, n)), 4);
    float side = sat(.5f + .5f * dot(n, V{.89f, -.18f, .197f}));
    V deep = mix(V{.0012, .007, .0174}, V{.005, .038, .059}, sun.dawn);
    V clear =
        mix(deep, sun.cyan,
            sat(.26f + .25f * n.z + .27f * u + .31f * side + .73f * crest));
    clear = clear * (.41f + .69f * bend + .21f * field);
    clear += V{.018, .126, .094} * (crest * (.73f + .6f * forward));
    clear = mix(clear,
                V{.169, .097, .033} * (.195f + .682f * sun.dawn) *
                    (.7f + field * .7f),
                cloudy);
    V reflect = d - n * (2 * dot(d, n));
    float glint = sat(dot(reflect, sun.source));
    // A bank of low cloud hides the direct source. Keep the long
    // broad reflection, attenuate the tiny mirror facets in the gale.
    float beam = .225f + .183f * tangent;
    V sheen = mix(sun.cyan, sun.skyfill * .65f, sat(reflect.z));
    sheen += sun.gold *
             (.134f * powf(glint, 28) +
              beam * (.52f * powf(glint, 148) + 1.014f * powf(glint, 594)));
    float dark = 1 - .637f * tangent;
    V c = mix(clear, sheen * (.42f + .384f * sat(reflect.z * 3)),
              (.113f + .51f * edge) * dark);
    c += sun.gold *
         ((.069f * powf(glint, 61) + beam * .37f * powf(glint, 422)) * dark);
    float strands = fb(.728f * x + tumble * .489f, 3.36f * y1 + 2.85f * field);
    float lacy = fb(1.29f * x + 4.48f * bend + .51f * tumble,
                    4.93f * y1 + 3.47f * field);
    float lace = ridge(lacy);
    float surface = hit.foam + .23f * (1 - tangent) * ramp(.498f, .71f, field) +
                    .081f * sun.gale;
    float tear = .762f * tangent * ramp(.536f, .817f, strands) *
                 ramp(.08f, .76f, z / tide.h);
    surface = surface * (.58f + .68f * ramp(.323f, .71f, bend));
    float down = sat(surface + tear + .149f * rush);
    float foam = down * ramp(.562f, .927f,
                             .478f * down + .306f * field + .233f * fine +
                                 .192f * grain + .175f * lace);
    foam += tangent * .104f * ramp(.413f, .674f, field) * strands;
    // Wind shreds the thin foam in the centre faster than at the lip.
    float shallow = (1 - ramp(1.4f, 3.f, z)) * (1 - tangent);
    foam = sat(foam) * (.92f - .25f * shallow);
    V froth = mix(V{.209, .299, .36}, V{.59, .65, .64}, sun.dawn);
    c = mix(c,
            froth *
                (.34f + .33f * n.z + .289f * forward + .37f * u + .26f * crest),
            foam);
    return c;
  }
  V floorColor(Contact hit, V d) const {
    V p = hit.p, n = hit.n;
    float x = p.x, y = p.y, z = p.z;
    float broad = fb(.671f * x, .692f * y);
    float sand = fb(4.42f * x + .796f * broad, 5.721f * y);
    float small = noise(x * 61, y * 68);
    float angle =
        x * 10.3f + 2.93f * y + 14.8f * broad + 4.8f * fb(x * 2, y * 2.7f);
    float thin =
        .5f + .247f * sinf(angle * 1.24f + 2.71f * sand) + .456f * (sand - .5f);
    float dry =
        ramp(11.29f, 17.921f, time + .022f * y + 2.28f * (broad - .48f)) *
        ramp(-.017f, .073f, z + .033f * (sand - .5f)) * (1 - tide.closing(y));
    float pool = ramp(-.037f, -.048f, z + .009f * (sand - .5f));
    float film = sat((1 - dry) * (.59f + .33f * thin) + pool);
    V bent = unit(n + V{.074f * (sand - .5f) + .034f * cosf(angle),
                        .077f * (thin - .5f) + .12f * (small - .5f), 0});
    V normal = unit(mix(bent, Z, pool * .965f) +
                    V{.016f * (thin - .5f),
                      .069f * (noise(x * 3.71f, y * 26 + time * 6) - .5f), 0} *
                        pool);
    V reflection = d - normal * (2 * dot(normal, d));
    float spec = powf(sat(dot(reflection, sun.source)), 185);
    float haze = powf(1 - sat(-dot(normal, d)), 3.1f);
    V color = mix(V{.073, .053, .037}, V{.613, .399, .237}, dry);
    float texture = (.442f + .193f * (thin - .5f) + .539f * broad +
                     .429f * sand + .361f * small);
    V l = unit(V{.26, 1, .27});
    float pass = people.blocks(p + n * .003f, l) ? .153f : 1.f;
    float corridor =
        ramp(-.05f, .78f, 1 - abs(x - axisY(y, tide.w)) / (tide.w * .51f));
    float sunlight = pass * (.24f + .76f * corridor);
    V c = color * texture *
          (sun.skyfill * .27f +
           sun.gold * (sunlight * .351f * sat(dot(l, bent))));
    V refl = mix(sun.skyfill * .23f, sun.mist * .766f, haze);
    if (pool > .005f) {
      Contact b{};
      b.t = 93;
      V eye = p + Z * .039f;
      waves.hit(eye, reflection, b);
      people.hit(eye, reflection, b);
      V r = b.mat == Water ? sun.cyan
            : b.mat        ? b.color * .17f
                           : sun.sky(reflection, true);
      refl = mix(refl, r, pool);
    }
    c = mix(c, refl, (.112f + .474f * haze + .321f * pool) * film);
    c += sun.gold * (.147f * film * spec * sunlight);
    return c;
  }
  V pixel(V d, float &depth) const {
    V o = camera.eye;
    Contact h{};
    h.t = 1500;
    waves.hit(o, d, h);
    fixedScene.hit(o, d, h);
    people.hit(o, d, h);
    depth = h.t;
    if (!h.mat)
      return sun.sky(d);
    V c;
    if (h.mat == Water)
      c = ocean(h, d);
    else if (h.mat == Ground)
      c = floorColor(h, d);
    else {
      float shade = sat(.61f * h.n.z + .412f * h.n.x + .24f);
      c = h.color * sun.skyfill * (.132f + .684f * shade);
      if (h.mat == Traveler || h.mat == Luggage) {
        float rim = powf(sat(1 + dot(h.n, d)), 2.66f);
        c = c * .469f + sun.gold * (rim * .083f);
      } else if (h.mat == Stone || h.mat == Weed) {
        c = c * (.46f + .47f * fb(h.p.x * 24, h.p.y * 26));
        c += sun.gold *
             (.058f *
              powf(sat(dot(d - h.n * (2 * dot(d, h.n)), sun.source)), 77));
      } else if (h.mat == Land)
        return mix(c, sun.sky(d), .513f);
    }
    return sun.fog(c, h.p, d, h.t);
  }
  static uint8_t display(float x) {
    x = max(0.f, x);
    float f = sat(x * (2.51f * x + .03f) / (x * (2.43f * x + .59f) + .14f));
    return uint8_t(powf(f, .455f) * 255 + .5f);
  }
  void draw(int width, int height, int samples, uint8_t *out) {
    vector<V> values(width * height);
    vector<float> depth(width * height, 1500);
#pragma omp parallel for schedule(dynamic, 3)
    for (int y = 0; y < height; y++)
      for (int x = 0; x < width; x++) {
        int k = x + y * width;
        V c{};
        for (int j = 0; j < samples; j++) {
          float a = (j + .5f) / samples, b = fract(.5f + j * .618034f);
          V d = camera.direction((x + a - width * .5f) / width,
                                 (height * .5f - y - b) / width);
          float distance;
          c += pixel(d, distance);
          depth[k] = min(depth[k], distance);
        }
        values[k] = c / float(samples);
      }
    spray(values, depth, width, height);
#pragma omp parallel for
    for (int k = 0; k < width * height; k++) {
      float u = (k % width + .5f) / width - .5f,
            v = (k / width + .5f) / height - .5f;
      V c = values[k] * (.952f - .619f * u * u - .498f * v * v);
      // The high camera sees both illuminated lips head-on. Give this
      // exposure a fixed highlight shoulder. No spatial or temporal filter.
      if (shot == 4) {
        float L = dot(c, V{.2126f, .7152f, .0722f});
        c = c * (.93f / (1.f + 2.17f * L)) + V{.004f, .006f, .008f};
      }
      out[k * 3] = display(c.x);
      out[k * 3 + 1] = display(c.y);
      out[k * 3 + 2] = display(c.z);
    }
  }
  void spray(vector<V> &values, const vector<float> &depth, int width,
             int height) const;
};
#include "spindrift.hpp"
extern "C" void picture(int shot, float t, float h, float w, int seed,
                        int width, int height, int samples, int threads,
                        uint8_t *out, float *record) {
  lock_guard<mutex> hold(guard);
  omp_set_num_threads(threads);
  prepare(seed);
  Frame frame(shot, t, h, w, seed);
  frame.draw(width, height, samples, out);
  record[0] = frame.line.feet.size() / 2;
  record[1] = frame.line.worstGap;
  record[2] = frame.water.f.size() + beach->m.f.size() + frame.line.m.f.size();
}

// Broadcast in Python. Also export the outgoing water state so seam error
// can be checked at identical places and instants without re-sampling a mesh.
extern "C" void chart(float t, float h, float w, int seed, int n,
                      const float *xy, float *out) {
  lock_guard<mutex> hold(guard);
  prepare(seed);
  Tide tide(h, w, t, seed);
#pragma omp parallel for num_threads(4)
  for (int i = 0; i < n; i++) {
    float x = xy[2 * i], y = xy[2 * i + 1];
    Datum d = tide.sample(x, y);
    State s = tide.outer.eval(x, y, t);
    float *row = out + 10 * i;
    row[0] = d.z;
    row[1] = d.u;
    row[2] = d.v;
    row[3] = d.foam;
    row[4] = d.fade;
    row[5] = beach->ground(x, y);
    row[6] = s.z + Tide::level;
    row[7] = s.u;
    row[8] = s.v;
    row[9] = s.foam;
  }
}
extern "C" void survey(int id, float seconds, float h, float w, int seed,
                       float *out) {
  lock_guard<mutex> hold(guard);
  prepare(seed);
  Frame frame(id, seconds, h, w, seed);
  auto a = frame.camera;
  Contact hit{};
  hit.t = 1500;
  frame.waves.hit(a.eye, a.forward, hit);
  fixedScene.hit(a.eye, a.forward, hit);
  frame.people.hit(a.eye, a.forward, hit);
  int k = 0;
  for (auto v : {a.eye, a.look, frame.sun.source}) {
    out[k++] = v.x;
    out[k++] = v.y;
    out[k++] = v.z;
  }
  out[k++] = 36 * a.focal;
  out[k++] = hit.t;
  out[k++] = a.eye.z - frame.tide.sample(a.eye.x, a.eye.y).z;
  out[k++] = a.eye.z - beach->ground(a.eye.x, a.eye.y);
}
