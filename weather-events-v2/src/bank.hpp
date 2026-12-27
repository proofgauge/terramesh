#pragma once
// A road descends to a quay. The reference points are centres of actual top faces.
constexpr V gauges[] = {{-.56f, 5.f, .74f}, {1.193f, 5.43f, 1.49f}, {-5.17f, 11.8f, 2.82f}};
void quay(Mesh &m) {
  RNG g{7491};
  auto lane = [](float y) { return .04f - .12f * y; };
  auto grade = [](float y) { return .58f - .104f * (y - 5); };
  patch(m, 98, 94, Sand, [&](float u, float v) {
    float y = -5 + v * 20, x = -12 + u * 24;
    float d = abs(x - lane(y));
    float z = grade(y) - .12f -
              (.29f + fb(.59f * x, .42f * y)) * (ramp(8, 13, y) + ramp(6, 9, d)) +
              ramp(1.8f, 4.2f, d) * (.63f * fb(.73f * x, .43f * y) - .31f);
    return Vertex{{x, y, z}, {}, colour(0x563b2b, 0xd4b274, fb(x, y)), 0};
  });
  patch(m, 34, 47, Stone, [&](float u, float v) {
    float y = -3 + v * 19, x = lane(y) + (u - .5f) * 3.04f;
    return Vertex{{x, y, grade(y)}, {}, colour(0x886441, 0xc4a879, fb(2 * x, y)), 0};
  });
  // Setts share a sloping bedding plane. Course centres align with the gauges.
  for (int i = -9; i <= 15; ++i) {
    float y = 5.f + i * .56f;
    for (int j = -2; j <= 2; ++j) {
      float x = lane(y) + .596f * j;
      float z = grade(y) + .04f;
      if (!i && !j) {
        x = gauges[0].x;
        y = gauges[0].y;
        z = gauges[0].z;
      }
      block(m, {x, y, z - .094f}, {.588f, .553f, .188f}, colour(0x937454, 0xdcbc93, g()), .11f,
            .015f);
    }
  }
  for (int s : {-1, 1}) {
    for (int i = -5; i <= 10; i++) {
      float y = 5.43f + i * .807f, x = lane(y) + s * 1.805f;
      float cap = gauges[1].z - (y - 5.43f) * .104f;
      int courses = s > 0 ? 4 : 2;
      if (s < 0)
        cap -= .49f;
      if (i == 0 && s > 0)
        x = gauges[1].x;
      if (i == 4 && s < 0)
        continue;
      for (int k = 0; k < courses + 1; k++)
        block(m, {x, y, cap - .1315f - k * .264f}, {k ? .45f : .54f, .80f, .263f},
              colour(0x816348, 0xd3b98b, g()), .121f, .026f);
    }
  }
  auto house = [&](V roof, float w, float d, int tier) {
    float x = roof.x, y = roof.y, z = roof.z;
    V mud = colour(0xb08053, 0xfce2be, g()), wood = rgb(0x522c1b), dark = rgb(0x281f1b);
    block(m, {x, y, (z - 5) * .5f}, {w, d, z + 5}, mud);
    block(m, {x, y, z - .10f}, {w + .37f, d + .37f, .20f}, mud * .58f);
    float f = y - d * .5f;
    block(m, {x + .15f * w, f, z - 1.43f}, {.83f, .13f, 1.9f}, dark);
    for (int j = -2; j <= 2; j++)
      block(m, {x + .15f * w + j * .146f, f - .064f, z - 1.44f}, {.141f, .071f, 1.85f},
            wood * g(.49f, 1.17f), 0, .01f, BARK);
    block(m, {x + .15f * w, f - .08f, z - .51f}, {1.09f, .28f, .15f}, mud * .66f);
    for (float sign : {-1.f, 1.f}) {
      if (sign < 0)
        block(m, {x - .238f * w, f, z - .93f}, {.69f, .078f, .65f}, dark);
      block(m, {x + sign * w * .5f, y + .122f * d, z - 1.11f}, {.07f, .68f, .74f}, dark);
      block(m, {x + sign * (w * .5f - .105f), y, z + .117f}, {.22f, d, .291f}, mud);
    }
    for (int j = -3; j <= 3; j++) {
      V a{x + j * w * .136f, f, z - .265f};
      m.stick(a + Y * .24f, a - Y * g(.195f, .38f), .076f, .068f, wood, 8);
    }
    if (tier)
      block(m, {x - .46f, y + .54f, z + .19f}, {w * .48f, d * .53f, .43f}, mud * .81f);
    for (int j = 0; j < 6; j++)
      block(m, {x - .416f * w + j * .168f * w, f, z - 2.26f}, {w * .164f, .28f, .384f},
            mud * g(.45f, .93f));
  };
  house(gauges[2], 4.24f, 4.66f, 0);
  house({-8.33f, 6.27f, 3.01f}, 3.94f, 4.31f, 0);
  house({8.39f, 12.41f, 2.614f}, 4.48f, 5.28f, 1);
  for (int s : {-1, 1})
    for (int j = 0; j < 11; j++) {
      float y = 18.45f + 6 * (j / 4) + g(-.69f, .69f);
      float x = s * (4.45f + 5.93f * (j % 4)) + g(-.59f, .59f);
      house({x, y, g(1.79f, 2.81f)}, g(4.12f, 5.13f), g(4.f, 5.f), j % 4 == 3);
    }
  for (int j = 0; j < 730; j++) {
    float x = g(-11, 11), y = g(-2, 13);
    if (abs(x - lane(y)) < 2.22f)
      continue;
    float r = g(.035f, .215f);
    rock(m, {x, y, grade(y) - .14f}, {r, r * 1.18f, r * .86f}, colour(0x66522e, 0xdbbd8b, g()),
         g, 5);
  }
}
