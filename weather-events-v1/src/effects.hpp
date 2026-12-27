#pragma once
V World::media(V c, V d, float distance) const {
    float x = d.x / d.y, y = d.z / d.y;
    if (wet > .001f) {
        float rain = fb(46 * x + 16 * y - 1.19f * t, 3.39f * y + .23f * t);
        float veil = .72f + .39f * rain + .31f * noise(12 * x + 4 * y - t * .372f, y);
        c = mix(c, rgb(0x80939d) * (.4f + rain * .87f),
                wet * (1 - expf(-.0042f * distance * veil)) * (.48f + rain * .28f));
    }
    if (id == 3 && e[DUST] > 0) {
        float v = cam.eye.z + 12.3f * y;
        float z = v + min(6.f, t * .81f);
        float n = fb(x * 31 - t * .38f, 1.27f * z);
        float width = .117f + .234f * e[SLIDE];
        float dust = gauss((x + .057f * n - .016f * t) / width) * (.28f + n * .88f) * ramp(6.4f, 1.f, v);
        float front = ramp(7, 12, distance);
        c = mix(c, colour(0xb78050, 0xffdaa0, n), sat(dust * front) * e[DUST] * .83f);
    }
    if (id == 5) {
        float u = x * 38 - 6, v = y * 38 + cam.eye.z;
        if (veil > 0) {
            float s = deck.field.fb(4 * x - .37f * t, 7 * y + .125f * t, 6);
            float front = ramp(.31f, -.24f, x + .44f * y - .39f * t + .81f - .217f * s);
            float dust = ramp(.62f, .13f, y - .171f * s) * front;
            V tint = colour(0x884220, 0xffc56f, .57f + .41f * s);
            c = mix(c, tint, veil * (1 - expf(-distance * .054f)) * (.103f + .897f * dust));
        }
        if (e[COLUMN] > 0 || night > 0) {
            float path = distance * d.y;
            float x0 = u - .069f * v - 1.17f * sin(.41f * v - t * .69f);
            float speed = t * .96f;
            if (abs(x0) > 20 || path < 14)
                return c;
            float n = deck.field.fb(.48f * x0, .32f * v - speed, 4);
            float amount = e[COLUMN];
            float flow = 0, lit = 0;
            // Accumulation through an irregular, rising, sunlit column.
            if (abs(x0) < 10.6f && path > 29) {
                for (int i = 0; i < 7; i++) {
                    float a = (i - 3) * 2.f;
                    V p{(x0 + x * a) * .413f, (v + a * y) * .382f - speed, a * .373f};
                    float wisps = deck.puffs(p, 1, -1.6f);
                    float R = 2.48f + .078f * v + .8f * sin(v * .91f - t * 2.43f) + 1.23f * n;
                    float q = ramp(-1.4f, 1.4f, R + 2.36f * wisps - dist(x0 + x * a, a)) *
                              ramp(38 + a, 39 + a, path) * ramp(10.6f, 8.f, abs(x0));
                    float k = (1 - flow) * q * .87f;
                    flow += k;
                    lit += k * sat(.81f - .102f * x0 - .68f * deck.field.n(p + V{-.39f, .14f, 0}));
                }
            }
            float alpha = flow * max(amount, .81f * night) * ramp(-2, 1.6f, v);
            V vapour = colour(0x716054, 0xffebce, lit);
            vapour = mix(vapour, colour(0x372535, 0xb5471c, lit), night);
            c = mix(c, vapour, alpha);
            c += V{1.27f, .343f, .028f} * (night * gauss(x0 * .14f) * (.32f + .35f * flow) *
                                           ramp(16.f, 35.f, path) * ramp(26, 10, v));
        }
    }
    if (mist > 0) {
        float fog = .71f + .37f * fb(7 * x - .39f * t, y * 11 + t * .1f);
        float path = min(90.f, distance);
        c = mix(c, colour(0x93acbd, 0xd4e0e4, fog),
                mist * (1 - expf(-.036f * path * fog)) * (1 - .49f * ramp(.12f, .45f, y)));
    }
    return c;
}
void World::paintParticles() {
    RNG g{87223};
    const float pixels = w / 960.f;
    auto dab = [&](float x, float y, float r, V c, float alpha, float z = 0) {
        if (x < -r || x > w + r || y < -r || y > h + r || alpha <= 0)
            return;
        r = max(.69f, r);
        for (int j = max(0, int(y - r)); j <= min(h - 1, int(y + r)); j++)
            for (int i = max(0, int(x - r)); i <= min(w - 1, int(x + r)); i++) {
                int k = i + w * j;
                float d = sq((i + .5f - x) / r) + sq((j + .5f - y) / r);
                if (d < 1 && z < depth[k])
                    image[k] = mix(image[k], c, sat(alpha * (1 - d)));
            }
    };
    if (wet > 0 || e[SNOW] > 0 || veil > 0) {
        bool snow = id == 6, sand = id == 5;
        float power = snow ? e[SNOW] : sand ? veil : wet;
        int n = snow ? 6300 : sand ? 10900 : 8300;
        for (int i = 0; i < n; i++) {
            float a = g(), b = g(), s = g(.165f, 1);
            float dx = snow      ? .068f * s + .043f * cos(3 * b + t * 2)
                       : sand    ? .57f * s
                       : id == 1 ? .93f * s
                                 : .244f * s;
            float dy = snow ? .26f * s : sand ? .018f : .944f * s;
            float u = a + t * (snow ? .071f * s : dx), v = b + t * dy;
            if (snow)
                u += .027f * sin(t * 1.69f + 13 * b);
            float x = (fract(u) * 1.19f - .095f) * w, y = (fract(v) * 1.21f - .105f) * h;
            float o = power * g(.038f, .358f) * (snow || sand ? 1.f : .8f), z = .58f + 1.84f / s;
            if (snow)
                dab(x, y, pixels * (.62f + 2.85f * powf(s, 3.51f)), white, o * 2.54f, z);
            else
                for (int j = 0; j < (sand ? 4 : 26); j++) {
                    float dt = .00076f * j;
                    dab(x + dx * w * dt, y + dy * h * dt, pixels * (.56f + .33f * s),
                        sand ? rgb(0xe3b572) : rgb(0xd4e9ef), o * (sand ? .8f : .36f), z);
                }
        }
    }
    if (e[DUST] > 0) {
        for (int i = 0; i < 3200; i++) {
            float age = fract(t * g(.31f, .57f) + g()), q = g(-1.5f, 1.73f);
            float z = g(1.f, 6.f) - 7.1f * sq(age);
            V p{q + .76f + .92f * age, g(2.79f, 4.93f) - age, z};
            V pt = project(p);
            float rad = g(.003f, .026f);
            dab(pt.x, pt.y, rad * pt.z, rgb(0xffd39e), e[DUST] * .34f * sin(age * pi) * ramp(0, .4f, z),
                len(p - cam.eye));
        }
    }
    if (e[SPRAY] > 0) {
        Swell waves(id, t, e[SWELL], 0);
        for (int j = 0; j < 375; j++) {
            float x = g(-12, 12), y = g(-6, 11);
            float age = fract(t * 1.378f + g()) * .726f;
            waves.t = t - age;
            State s = waves.query(x, y);
            float a = s.foam * sin(age * pi / .726f) * e[SPRAY];
            for (int k = 0; k < 38; k++) {
                V p{x + age * g(2.3f, 5.91f) + g(-.28f, .28f), y - age * g(.4f, 3.41f),
                    s.z + age * g(1.31f, 4.44f) - 4.905f * age * age};
                V q = project(p);
                float radius = g(.006f, .034f);
                dab(q.x, q.y, radius * q.z, rgb(0xdff7ff), .66f * a, len(p - cam.eye));
            }
        }
    }
    if (e[BOLT] > 0) {
        // One stationary branching channel, a single envelope, no global lift.
        auto line = [&](float x, float y, float a, float b, float r) {
            int N = 1 + int(dist(a - x, b - y));
            for (int i = 0; i < N; i++) {
                float u = float(i) / N;
                dab(mix(x, a, u), mix(y, b, u), r * pixels, V{1.4f, 1.62f, 2}, e[BOLT] * .82f, 131);
            }
        };
        float x = .773f * w, y = -.05f * h;
        for (int k = 0; k < 45; k++) {
            float a = x + w * g(-.016f, .011f), b = y + h * g(.005f, .022f);
            if (k % 6 == 2) {
                float q = x, r = y;
                for (int j = 0; j < 12; j++) {
                    float xx = q + g(-.017f, .005f) * w, yy = r + g(-.003f, .017f) * h;
                    line(q, r, xx, yy, .974f);
                    q = xx;
                    r = yy;
                }
            }
            line(x, y, a, b, 1.94f);
            x = a;
            y = b;
        }
    }
}
void World::lights() {
    if (e[FLAME] <= 0)
        return;
    const float t = this->t * .46f;
    const V root = {6, 29, -.34f};
    const float seed = 4.39f, size = 21.4f;

    RNG hot{4711};
    for (int j = 0; j < 20; j++) {
        float phase = seed + golden * j;
        float ht = hot(.62f, 1.33f);
        float a = hot(.028f, .059f);
        V start = root + hot.disk(2.14f);
        float speed = 1.27f;
        int N = clamp(int(size * ht * project(start).z * .47f), 60, 340);
        for (int l = 0; l < N; l++) {
            float v = (l + .5f) / N;
            float u = v * ht;
            float local = t - u * (.901f);
            float bend = .017f;
            float breeze = .059f + bend;
            float flow = .36f * sinf(4.75f * local + seed) + .278f * sinf(6.33f * local + seed * .53f) +
                         .31f * sinf(9.4f * local + phase + v * 1.73f) +
                         .21f * sinf(11.77f * local + phase * .38f + v * 6.33f);
            float roll = .51f * sinf(speed * 4.39f * local + phase + v * 4) +
                         .42f * cosf(speed * 3.32f * local + phase + v * 9.71f);
            float tip =
                1.f + (.179f) * (.7f * sinf(3.27f * t + phase) + .48f * sinf(4.939f * t + phase * .35f));
            float neck = .68f + .32f * smooth(v * 7);
            float width = neck * powf(max(.0001f, 1 - v), .613f);
            width *= 1 + roll * (.331f) + flow * (.46f);
            width *=
                1 + .218f * sinf(16 * v - 6.11f * t + phase) + .211f * sinf(34 * v - 11.54f * t + phase);
            {
                float tears = sin(26.4f * v - 10.7f * t + phase * 3.728f) +
                              .54f * cosf(41.3f * v - 13.64f * t + phase);
                width *= max(.014f, 1 + v * .743f * tears);
            }
            float radius = size * a * width;
            if (radius <= 0)
                continue;
            float x = u * ((.16f + .84f * u) * breeze + (.12f + .88f * v) * flow * (.159f));
            float y = roll * u * (.084f);
            V p = start + V{x, y, u * tip} * size;
            {
                float lobe = 2.82f * phase - 8.44f * t + v * 19 +
                             2.14f * sinf(3.7f * phase + v * 11.41f - 4.59f * t);
                p.x += size * (.019f * sinf(lobe) + .005f * sinf(39 * v - 12 * t + phase)) * v;
                p.z += size * .011f * v * cosf(lobe);
            }
            p = p - (start - root) * (.599f * v);
            V o = project(p);
            float scale = o.z;
            float rad = radius * scale;
            float thickness = max(1.28f, rad * (.484f) + .68f);
            float extent = max(.94f, rad * 1.34f);
            float dz = size * ht * scale / N;
            float decrease = min(1.f, rad / .95f);
            float distTo = len(p - cam.eye) - .16f * radius;

            float energy = .866f * e[FLAME];
            float inner = .154f;
            float hollow = (.972f) * smooth(1 - (v - inner) * 2.29f);
            for (int b = max(0, int(o.y - thickness)); b <= min(h - 1, int(o.y + thickness)); b++) {
                float q = sq((b + .5f - o.y) / thickness);
                if (q > 1)
                    continue;
                for (int i = max(0, int(o.x - extent)); i <= min(w - 1, int(o.x + extent)); i++) {
                    int k = b * w + i;
                    if (distTo > depth[k])
                        continue;
                    float f = (i + .5f - o.x) / extent;
                    float s = f * f + q;
                    s += .181f * sinf(8.5f * f + phase + 14 * v - local * 5.7f) * f +
                         .076f * sinf(11 * f - 32 * v + phase + t * 9.1f) * f;
                    if (s >= 1)
                        continue;
                    float d = sqrtf(1 - s);
                    float chord = d - hollow * sqrtf(max(0.f, .523f - s));
                    float mix0 = clamp((1 - v * v) * (.9f - .45f * s) + .092f * flow, 0.f, 1.f);
                    V c = mix(V{1.18f, .071f, .003f}, V{1.65f, .612f, .136f}, mix0 * mix0);

                    float hot = energy * chord * decrease * (.28f + .72f * width) * dz / thickness;
                    hot *= smooth((1 - v) * 7) * smooth((1 - s) * 3.39f) * .97f;
                    image[k] += c * hot;
                }
            }
        }
    }
}
