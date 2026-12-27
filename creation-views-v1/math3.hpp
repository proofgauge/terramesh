#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <embree4/rtcore.h>
#include <omp.h>
#include <utility>
#include <vector>
using namespace std;
constexpr float pi = 3.14159265f, rad = pi / 180;
struct V {
  float x = 0, y = 0, z = 0;
  V operator+(V b) const { return {x + b.x, y + b.y, z + b.z}; }
  V operator-(V b) const { return {x - b.x, y - b.y, z - b.z}; }
  V operator-() const { return {-x, -y, -z}; }
  V operator*(V b) const { return {x * b.x, y * b.y, z * b.z}; }
  V operator*(float k) const { return {k * x, k * y, k * z}; }
  V operator/(float k) const { return *this * (1 / k); }
};
constexpr V Z{0, 0, 1}, X{1, 0, 0}, Y{0, 1, 0}, W{1, 1, 1};
inline float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline float sq(float a) { return a * a; }
inline float len(V a) { return sqrtf(dot(a, a)); }
inline V unit(V a) { return a / max(1e-12f, len(a)); }
inline V cross(V a, V b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
template <class T> inline T mix(T a, T b, float k) { return a + (b - a) * k; }
inline float sat(float a) { return min(1.f, max(0.f, a)); }
inline float curve(float k) { return k * k * (3 - 2 * k); }
inline float ramp(float a, float b, float x) { return curve(sat((x - a) / (b - a))); }
inline float bell(float x) { return expf(-x * x); }
inline V col(int c) {
  return V{float(c >> 16 & 255), float(c >> 8 & 255), float(c & 255)} / 255.f;
}
inline uint32_t scramble(uint32_t i) {
  i ^= i >> 16;
  i *= 0x7feb352d;
  i ^= i >> 15;
  i *= 0x846ca68b;
  return i ^ (i >> 16);
}
inline float pick(uint32_t i) { return float(scramble(i) >> 8) / 16777216.f; }
struct Rand {
  uint32_t key;
  float operator()(float a = 0, float b = 1) { return mix(a, b, pick(++key)); }
};
inline float noise(float x, float y, uint32_t seed = 0) {
  constexpr uint32_t dx = 0xC897B335, dy = 0x5d583655;
  int i = floorf(x), j = floorf(y);
  float s = curve(x - i), t = curve(y - j);
  uint32_t n = i * dx + j * dy + seed;
  return mix(mix(pick(n), pick(n + dx), s), mix(pick(n + dy), pick(n + dx + dy), s), t);
}
inline float fb(float x, float y, int n = 5) {
  float v = 0, w = .52f;
  for (int k = 0; k < n; k++) {
    v += w * noise(x, y, k * 3467);
    float a = x * 1.82f + y * .972f;
    y = -x * .972f + y * 1.82f + 3.8f;
    x = a - 1.3f;
    w *= .5f;
  }
  return v;
}
inline float ridge(float x, float y, int n = 6) {
  float a = 0, w = .58f;
  for (int i = 0; i < n; i++) {
    float r = 1 - fabsf(noise(x, y, 23 * i) * 2 - 1);
    a += w * r * r;
    float b = x * 1.75f - y * 1.05f;
    y = 1.05f * x + 1.75f * y + 4.7f;
    x = b - .6f;
    w *= .48f;
  }
  return a;
}
enum Kind : uint32_t {
  STONE,
  DIRT,
  PEBBLE,
  BARK,
  GREEN,
  STEM,
  PETAL,
  HEART,
  BUD,
  LEAF,
  WET,
  CLOTH,
  SKIN,
  DROP,
  CASCADE,
  FOAM,
  CLAY,
  GOLD,
  DUNE
};
struct Face {
  uint32_t a, b, c;
};
struct Mat {
  V color;
  Kind kind;
};
struct Hit {
  V p, n, c;
  Kind k;
  float t;
  float attr;
};
struct Mesh {
  vector<V> v;
  vector<Face> f;
  vector<Mat> paint;
  vector<float> tag;
  RTCGeometry geom = nullptr;
  int at(V p, float data = 0) {
    v.push_back(p);
    tag.push_back(data);
    return int(v.size() - 1);
  }
  void tri(int a, int b, int c, V co, Kind m) {
    f.push_back({uint32_t(a), uint32_t(b), uint32_t(c)});
    paint.push_back({co, m});
  }
  void quad(int a, int b, int c, int d, V co, Kind m) {
    tri(a, b, c, co, m);
    tri(c, d, a, co, m);
  }
  void patch(V a, V b, V c, V d, V co, Kind m) {
    int k = at(a);
    at(b);
    at(c);
    at(d);
    quad(k, k + 1, k + 2, k + 3, co, m);
  }
  void box(V p, V d, V co, Kind m) {
    int a = v.size();
    for (int i = 0; i < 8; i++)
      at(p + V{i & 1 ? d.x : -d.x, i & 2 ? d.y : -d.y, i & 4 ? d.z : -d.z});
    for (int i : {1, 2, 4}) {
      int j = i == 4 ? 1 : i * 2, k = 7 - i - j;
      for (int b : {a, a + i})
        quad(b, b + j, b + j + k, b + k, co, m);
    }
  }
  void stick(V a, V b, float r, float q, V c, Kind m, int n = 6) {
    V dir = unit(b - a), e = unit(cross(dir, fabsf(dir.z) > .95f ? X : Z)), g = cross(dir, e);
    int k = v.size();
    for (int i = 0; i < n; i++) {
      float an = 2 * pi * i / n;
      V d = e * cosf(an) + g * sinf(an);
      at(a + d * r);
      at(b + d * q);
    }
    for (int i = 0; i < n; i++) {
      int x = k + 2 * i, y = k + 2 * ((i + 1) % n);
      quad(x, x + 1, y + 1, y, c, m);
      if (i >= 2) {
        tri(k, x - 2, x, c, m);
        tri(k + 1, x - 1, x + 1, c, m);
      }
    }
  }
  void oval(V p, V r, V c, Kind m, int n = 8, float rough = 0, uint32_t key = 0) {
    int k = v.size();
    int h = max(3, n / 2);
    for (int i = 0; i <= h; i++)
      for (int j = 0; j < n; j++) {
        float b = (float(i) / h - .5f) * pi, t = 2 * pi * (j + (i & 1) * .41f) / n;
        V d = {cosf(b) * cosf(t), cosf(b) * sinf(t), sinf(b)};
        at(p + d * r * (1 + rough * (2 * pick(key + v.size()) - 1)), sinf(b));
        if (i == 0)
          continue;
        int a = k + i * n + j, bx = k + i * n + (j + 1) % n;
        quad(a, bx, bx - n, a - n, c, m);
      }
  }
  void commit(RTCDevice d, RTCScene s, unsigned id, bool moving) {
    if (f.empty())
      return;
    geom = rtcNewGeometry(d, RTC_GEOMETRY_TYPE_TRIANGLE);
    if (moving)
      rtcSetGeometryBuildQuality(geom, RTC_BUILD_QUALITY_REFIT);
    rtcSetSharedGeometryBuffer(geom, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, v.data(), 0,
                               sizeof(V), v.size());
    rtcSetSharedGeometryBuffer(geom, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, f.data(), 0,
                               sizeof(Face), f.size());
    rtcCommitGeometry(geom);
    rtcAttachGeometryByID(s, geom, id);
    rtcReleaseGeometry(geom);
  }
  void refit() {
    if (!geom)
      return;
    rtcUpdateGeometryBuffer(geom, RTC_BUFFER_TYPE_VERTEX, 0);
    rtcCommitGeometry(geom);
  }
};
struct Lens {
  V eye, aim, right, up;
  float lens;
  Lens(const float *p)
      : eye{p[0], p[1], p[2]}, aim(unit(V{p[3], p[4], p[5]} - eye)), right(unit(cross(aim, Z))),
        up(cross(right, aim)), lens(p[6]) {}
  V ray(float x, float y) { return unit(aim * lens + right * x + up * y); }
};
