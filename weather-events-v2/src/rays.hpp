#pragma once
#include "field.hpp"
#include <embree4/rtcore.h>
#include <memory>
#include <omp.h>
struct Contact {
    float t;
    V p, n, color;
    float foam;
    int mat;
};
RTCDevice device = nullptr;
struct Rays {
    RTCScene scene = nullptr;
    Mesh *mesh = nullptr;
    ~Rays() { reset(); }
    void reset() {
        if (scene) {
            rtcReleaseScene(scene);
            scene = nullptr;
        }
    }
    void bind(Mesh &m, bool changing) {
        reset();
        mesh = &m;
        if (m.f.empty())
            return;
        scene = rtcNewScene(device);
        if (changing)
            rtcSetSceneBuildQuality(scene, RTC_BUILD_QUALITY_LOW);
        auto g = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_TRIANGLE);
        rtcSetSharedGeometryBuffer(g, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, m.v.data(), 0,
                                   sizeof(Vertex), m.v.size());
        rtcSetSharedGeometryBuffer(g, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, m.f.data(), 0,
                                   sizeof(Face), m.f.size());
        rtcCommitGeometry(g);
        rtcAttachGeometry(scene, g);
        rtcReleaseGeometry(g);
        rtcCommitScene(scene);
    }
    void hit(V p, V d, Contact &h) const {
        if (!scene)
            return;
        RTCRayHit q = {};
        q.ray = {p.x, p.y, p.z, .00008f, d.x, d.y, d.z, 0, h.t, ~0u, 0, 0};
        q.hit.geomID = RTC_INVALID_GEOMETRY_ID;
        rtcIntersect1(scene, &q);
        if (q.hit.geomID == RTC_INVALID_GEOMETRY_ID)
            return;
        Face f = mesh->f[q.hit.primID];
        auto &v = mesh->v;
        Vertex a = v[f.a], b = v[f.b], c = v[f.c];
        float s = q.hit.u, t = q.hit.v, k = 1 - s - t;
        V n = unit(a.n * k + b.n * s + c.n * t);
        if (dot(d, n) > 0)
            n = -n;
        h = {q.ray.tfar,
             p + d * q.ray.tfar,
             n,
             a.c * k + b.c * s + c.c * t,
             a.flex * k + b.flex * s + c.flex * t,
             f.mat};
    }
    bool blocks(V p, V d) const {
        if (!scene)
            return false;
        RTCRay ray = {p.x, p.y, p.z, .00044f, d.x, d.y, d.z, 0, 90, ~0u, 0, 0};
        rtcOccluded1(scene, &ray);
        return ray.tfar < 0;
    }
};
