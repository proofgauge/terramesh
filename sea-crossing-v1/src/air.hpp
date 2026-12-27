#pragma once
#include "shore.hpp"

struct Lens {
  V eye, look, forward, right, up;
  float focal;
  Lens(int shot, float t, float w, float h) {
    float k = t * .125f;
    switch (shot) {
    case 1:
      eye = {-4.46f - .773f * k, -5.51f, 3.544f + .516f * k};
      look = {2.43f, 26.7f, 6.761f};
      focal = 1.041f;
      break;
    case 2:
      eye = {min(2.471f, .243f * w), -3.641f + 1.563f * k,
             2.531f - 1.998f * smooth(k)};
      look = {-.317f, 10, 1.236f + .71f * k};
      focal = .814f;
      break;
    case 3:
      eye = {-min(.241f * w, 3.52f) + .637f * k, -1.124f + 2.35f * k,
             1.173f + .232f * k};
      look = {.37f, 25.831f, 2.624f + .147f * h};
      focal = .771f;
      break;
    default:
      eye = {.387f * w, -6.45f, 6.633f + .857f * h + .061f * w + .652f * k};
      look = {-.119f * w, 29.452f, 2.427f};
      focal = .957f;
    }
    forward = unit(look - eye);
    right = unit(cross(forward, Z));
    up = cross(right, forward);
  }
  V direction(float x, float y) const {
    return unit(forward * focal + right * x + up * y);
  }
};
struct Air {
  float t, dawn, gale, shift;
  V source, low, top, skyfill, mist, gold, cyan;
  Air(float seconds, int seed) : t(seconds) {
    dawn = ramp(3, 32, t);
    gale = ramp(0, 4, t) * (1 - ramp(24, 31, t));
    shift = seed * 3.421f;
    source = unit(V{.021f, 1, .081f + .048f * dawn});
    low = mix(V{.076, .128, .181}, V{.651, .393, .207}, dawn);
    top = mix(V{.0023, .0057, .0168}, V{.041, .098, .153}, dawn);
    skyfill = mix(V{.092, .132, .182}, V{.29, .369, .42}, dawn);
    mist = mix(V{.051, .107, .144}, V{.431, .377, .314}, dawn);
    gold = mix(V{.523, .437, .297}, V{1.6, .947, .482}, dawn);
    cyan = mix(V{.016, .046, .074}, V{.061, .157, .189}, dawn);
  }
  V sky(V d, bool reflection = false) const {
    float v = max(0.f, d.z);
    float glare = sat(dot(d, source));
    V sky = mix(low, top, sat(1.64f * sqrtf(v)));
    float u = d.x * 3.9f + shift, w = 6.24f * d.z + 4 * d.y;
    float a = fb(u - .064f * t, w + .176f * t);
    float b = fb(2.421f * u + a, 2.36f * w + 2 * a + .396f * t);
    float r = noise(13 * u + 5 * b, 11 * w + 3 * b + 1.752f * t);
    float field = .72f * a + .44f * b + .056f * r + .104f * gale;
    float cov = ramp(.421f, .866f, field) * ramp(-.027f, .117f, v);
    float light = .75f * powf(glare, 14) + .63f * powf(glare, 67);
    V cloud = mix(skyfill * .106f, sky * .242f, ramp(.65f, .93f, field));
    cloud = cloud * (.63f + .614f * b);
    sky = mix(sky, cloud, cov);
    sky +=
        gold * ((1 - cov * .927f) * (.074f * light + .431f * powf(glare, 92) +
                                     3.26f * powf(glare, 695)));
    // A wind-sheared stack of turbulent layers. The tail is at the far end
    // of the shallow channel, with illumination coming from behind it.
    if (d.y > .39f && abs(d.x) < .54f) {
      float x = d.x / d.y, z = d.z / d.y;
      float billow = fb(18 * x + 4.66f + shift, 14 * z - t * .186f);
      float curl =
          fb(44 * x + 7 * billow + shift, 38 * z + 3.72f * billow - t * .58f);
      float vel =
          .028f * sinf(23 * z + t * .44f) + .051f * sinf(8 * z - .22f * t);
      float r = .045f + .15f * max(0.f, z) + .09f * ramp(.215f, .45f, z);
      float side = (x + .017f - vel + .329f * (billow - .5f) * (.41f + z) +
                    .067f * (curl - .5f)) /
                   r;
      float feather =
          reflection ? 0 : noise(123 * x + 3 * curl, 141 * z - t * 2);
      float depth = ramp(1.47f, .54f,
                         abs(side) + .347f * (.52f - curl) + .102f * feather);
      depth *= ramp(-.071f, .051f, z) * ramp(.6f, .283f, z);
      V plume = skyfill * (.073f + .121f * curl + .27f * sq(billow));
      plume += gold *
               (.083f * curl + .56f * powf(abs(sat(side * .5f + .5f)), 4) +
                .571f * sq(side)) *
               (.085f + light * .19f);
      sky = mix(sky, plume, depth * .964f);
    }
    return sky;
  }
  V fog(V c, V p, V d, float depth) const {
    float light = powf(sat(dot(d, source)), 16);
    float haze =
        1 -
        expf(-depth * (.0036f + .0032f * gale + .0046f * bell(p.z * 1.057f)));
    V sourceColor = mist * .726f + gold * (.228f * light);
    return mix(c, sourceColor, sat(haze));
  }
};
