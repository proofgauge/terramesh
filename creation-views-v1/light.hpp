#pragma once
#include "math3.hpp"
struct Air {
  int id;
  float u, day;
  V sun, moon, light, horizon, top, glow;
  V gal[3]{};
  Air(int i, float t, int mode, float *mw) : id(i), u(t) {
    day = (id == 0 ? ramp(.29f, .73f, u) : id == 1 ? 0.f : 1.f);
    if (mode == 1)
      day = 1;
    if (mode == 2)
      day = 0;
    if (mode == 3)
      day = 1;
    sun = unit(V{-.327f, 1, .237f});
    if (id == 2)
      sun = unit(V{.4f, .62f, .94f});
    if (id == 3)
      sun = unit(V{-.48f, 1, .318f});
    if (id == 4)
      sun = unit(V{.39f, .92f, 1.2f});
    if (id == 5)
      sun = unit(V{.34f, .95f, .282f});
    if (mode == 3)
      sun = unit(V{-.32f, .36f, .94f});
    moon = unit(V{.134f, 1, .27f});
    light = mix(col(0x90b8ee), col(id == 4 ? 0xffecaf : 0xffd39b), day);
    horizon = mix(col(0x334666), col(id == 4 ? 0xfde6b2 : 0xffdfaf), day);
    top = mix(col(0x06112d), col(id == 3 ? 0x385782 : 0x5682a3), day);
    glow = mix(col(0x6785b4), col(0xffbb72), day);
    if (mode == 3)
      horizon = col(0xc8e2ef);
    if (mw)
      for (int k = 0; k < 3; k++)
        gal[k] = V{mw[3 * k], mw[3 * k + 1], mw[3 * k + 2]};
  }
  V band(V d) const {
    float y = dot(gal[2], d), x = dot(gal[1], d);
    float bulge = max(0.f, dot(gal[0], d));
    float z = fb(x * 8, y * 14, 5);
    float gas = fb(x * 43 + z * 3, y * 57 - z * 2, 5);
    float dust = fb(x * 72 - 4 * z, y * 91 + gas * 3, 4);
    float lo = .061f * (1 + bulge);
    float a = (.18f + 1.24f * gas) * (.24f + .93f * z);
    float e = bell((y + .047f * (z - .5f)) / lo);
    float lane = bell((y - .022f - .107f * (z - .5f) + .05f * (gas - .5f)) / .033f);
    float neb =
        e * a * (.36f + .69f * bulge * bulge) * (.26f + 1.33f * dust) * (1 - .88f * lane);
    return (mix(col(0x629cf0), col(0xffcf99), .82f * bulge) * (.46f * neb) +
            col(0x696da2) * (.14f * a * bell(y / .28f))) *
           ramp(-.03f, .19f, d.z);
  }
  V sky(V d) const {
    float alt = max(d.z, 0.f);
    V c = mix(top, horizon, expf(-alt * 4.45f));
    if (id == 1 && day == 0)
      return c * .78f + band(d);
    if (id == 2)
      return mix(col(0xaecad0), col(0xffe5a7), .69f - .88f * d.z + .28f * fb(d.x * 9, d.z * 8));
    float x = d.x / (.17f + alt), y = d.y / (.17f + alt);
    float a = fb(x * 1.13f + u * .68f, y * 1.6f, 5);
    float q = fb(x * 3.8f + a * 2 + u * 1.47f, y * 4.9f + a * 1.68f, 5);
    float h = .54f * a + .46f * q + .04f * ridge(x * 7 + u * 2, y * 11, 3);
    float den = ramp(.378f, .629f, h) * ramp(.008f, .078f, alt);
    if (id == 5)
      den *= .61f;
    float rs = sqrtf(max(0.f, 2 - 2 * dot(d, sun)));
    float rm = sqrtf(max(0.f, 2 - 2 * dot(d, moon)));
    float glowin = expf(-3.54f * rs);
    c = c + glow * (day * .46f * glowin + (.64f * expf(-8 * rm)) * (1 - day));
    V lit = mix(col(0xb1d4fc) * .35f, col(0xffe0ad), day);
    V deep = mix(col(0x111d3a), col(id == 3 ? 0x464961 : 0x635b67), day);
    V cloud = mix(lit, deep, ramp(.45f, .697f, h + .076f * (a - .47f))) +
              glow * (.34f * (.68f - h) + .27f * day * glowin);
    c = mix(c, cloud, den);
    if (id == 0 || id == 3 || id == 5) {
      c = c + col(0xffdea2) * day * (1 - .84f * den) *
                  (.9f * expf(-rs * 19) + 1.13f * bell(rs / .028f));
      if (id == 0) {
        float disk = ramp(.0124f, .0104f, rm);
        c = c + col(0xfff3da) * (1 - day) * disk * (1 - .78f * den) *
                    (.91f + .31f * noise(240 * d.x, 240 * d.z));
      }
    }
    return c;
  }
  float beams(float x, float y, float t) const {
    float u0 = x - .39f * y + .018f * sinf(y * 3) + .86f * u;
    float a = noise(u0 * 5, 1.85f * y + .71f * u);
    return ramp(.34f, .96f, .76f * a + .24f * noise(u0 * 31, y * 1.61f + u * 1.68f)) *
           (.81f + .19f * sinf(t));
  }
  V air(V c, V eye, V d, float dist) const {
    if (id == 2)
      return mix(c, col(0xdcbb77), .51f * ramp(.04f, .91f, dist));
    float reach[] = {.00032f, .015f, .1f, .0034f, .021f, .000136f};
    float fog = 1 - expf(-dist * reach[id]);
    V mist = mix(col(0x283c5d), mix(col(0x83a5bc), horizon, .37f + .44f * fog), day);
    float align = max(0.f, dot(d, sun));
    if (id == 0 || id == 3 || id == 5) {
      float height = eye.z + dist * d.z;
      float far = ramp(280, 3300, height);
      V m = mix(mist, top, .32f * far);
      c = mix(c, m, fog * .91f);
      if (id == 5) {
        float h = eye.z + dist * .6f * d.z;
        c = mix(c, horizon, .24f * bell((h - 610) / 241.f) * fog);
        if (eye.z > 520 && d.z < -.003f) {
          for (int j = 0; j < 3; j++) {
            float base = 641.f + j * 104.f;
            float t = (base - eye.z) / d.z;
            if (t <= 0 || t >= dist)
              continue;
            V p = eye + d * t;
            float x = p.x * .0017f, y = p.y * .0017f;
            float g = fb(x - .46f * u + .19f * j, y, 5);
            float density = ramp(.49f, .82f, g) * ramp(0, 301, t) * ramp(0, 227, dist - t) *
                            ramp(5800, 1500, t) * ramp(.035f, .26f, -d.z) *
                            ramp(0, 204, eye.z - base);
            c = mix(c, mix(col(0xadc4cf), col(0xffedca), ramp(.31f, .73f, g)), density * .51f);
          }
        }
      }
    } else
      c = mix(c, mist, fog * .75f);
    if (id == 0 || id == 4) {
      float k = id == 0 ? 1.93f : 1.46f;
      float horizontal = d.x / max(.31f, d.y);
      float y = d.z / max(.31f, d.y);
      float a = beams((horizontal - .11f) * k, y * k, 1.3f);
      if (id == 0) {
        float slope = (horizontal - mix(.134f, -.327f, day)) / (.88f - y);
        a = beams(slope * k + u * 1.3f, .24f * y * k, 1.3f) *
            (.31f + .69f * bell(slope / .69f));
      }
      a *= id == 0 ? ramp(400, 4000, dist) * ramp(.31f, .105f, y) : ramp(1, 16, dist);
      a *= id == 4 ? .29f * (.4f + .6f * align) : .33f * (.18f + .82f * align);
      c = c + light * a;
    }
    return c;
  }
  V water(V p, V d, float dist) const {
    float scale = id == 0 ? .36f : id == 4 ? 9.f : .145f;
    float x = p.x * scale, y = p.y * scale;
    float t = u * (id == 4 ? 10 : 4);
    float a = noise(x * .19f, y * .59f - t * .16f);
    float b = noise(x * .67f + t * .08f, y * 1.25f + 1.37f * a - t * .44f);
    float q = noise(x * 1.19f, y * 3.4f - t + 1.25f * b);
    float waves = (a - .5f) * .39f + (b - .5f) * .38f + (q - .5f) * .23f;
    float soft = 1 / (1 + .0061f * dist * scale);
    float dx = d.x / max(.2f, d.y);
    float shine = bell((dx + .327f + .23f * waves) / .135f) * day +
                  bell((dx - .134f + .27f * waves) / .082f) * (1 - day);
    if (id == 5) {
      // Match the river's glint to this sun and reduce the resolved chop with range.
      waves *= .38f / (1.f + .003f * dist);
      shine = .29f * bell((dx - sun.x / sun.y + .15f * waves) / .13f) * day;
    }
    float f = soft * (.42f + waves) + .58f;
    V deep = mix(col(0x0e2742), col(id == 4 ? 0x16524e : 0x176076), day);
    V surface = mix(deep, mix(top, horizon, .47f), sat(.36f + .57f * waves + .34f * d.z));
    float g = ramp(.04f, .33f, waves) * soft;
    if (id == 4) {
      shine *= .12f;
      surface = surface + col(0xb6cd9c) * (.16f * a + .28f * g);
    }
    return surface * f + light * ((.21f + g * 1.28f) * shine + .036f * f);
  }
};
