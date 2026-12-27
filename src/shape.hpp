#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr float pi=3.14159265f, tau=2*pi, golden=2.39996323f;
float sat(float x) { return clamp(x,0.f,1.f); }
float smooth(float x){ x=sat(x);return x*x*(3-2*x); }
struct V {
    float x=0,y=0,z=0;
    V operator+(V q)const{return {x+q.x,y+q.y,z+q.z};}
    V operator-(V q)const{return {x-q.x,y-q.y,z-q.z};}
    V operator-()const{return {-x,-y,-z};}
    V operator*(float a)const{return {x*a,y*a,z*a};}
    V operator*(V q)const{return {x*q.x,y*q.y,z*q.z};}
    V operator/(float a)const{return *this*(1/a);}
    void operator+=(V p){*this=*this+p;}
};
V operator*(float a,V v){return v*a;}
float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
float len(V v){return sqrtf(dot(v,v));}
constexpr V Z={0,0,1},X={1,0,0},Y={0,1,0};
V unit(V a){float m=len(a);return m>1e-9f?a/m:Z;}
V ray(float a){return {cosf(a),sinf(a),0};}
V rgb(int c){V v=V{float(c>>16),float((c>>8)&255),float(c&255)}/255;return v*v;}
template<class T> T mix(T a,T b,float s){return a+(b-a)*s;}
uint32_t hash32(uint32_t x) {
    x^=x>>16;x*=0x7feb352dU;x^=x>>15;x*=0x846ca68bU;return x^(x>>16);
}
struct RNG {
    unsigned seed;
    float get(){return float(hash32(seed++)>>8)/16777216.f;}
    float operator()(float a=0,float b=1){return mix(a,b,get());}
    int pick(int n){return int(get()*n);}
    float angle(){return get()*tau;}
    V disk(float r=1){float a=angle();return ray(a)*(sqrtf(get())*r);}
    V jitter(float r=1){V d=disk(r);return d+Z*(*this)(-r,r);}
};
enum Surface {BARK, LEAF, OLIVE, FRUIT, SCALE, DRY, PETAL, MATTE, STONE};
struct Vertex {V p,n,c; float flex;};
struct Face {int a,b,c,mat;};
struct Mesh {
    vector<Vertex> v;
    vector<Face> f;
    int put(V p,V n,V c,float flex=0){
        v.push_back({p,n,c,flex});return int(v.size())-1;
    }
    void tri(int a,int b,int c,int mat){f.push_back({a,b,c,mat});}
    void quad(int a,int b,int c,int d,int mat){tri(a,b,c,mat);tri(c,d,a,mat);}
    // Tapered generalized cylinder with a parallel-transported cross section.
    // Each longitudinal fibre follows a persistent phase through bends.
    void tube(const vector<V>& p,float r0,float r1,V c,int ns=6,float rib=0,
              float phase=0,int mat=BARK,float twist=0,float pinch=1){
        int last=int(p.size())-1,start=v.size();
        V axis=unit(p[1]-p[0]),u=unit(cross(axis,abs(axis.x)>.8f?Y:X));
        for(int i=0;i<=last;i++){
            float t=float(i)/last;
            axis=unit(p[min(last,i+1)]-p[max(0,i-1)]);
            u=unit(u-axis*dot(axis,u));
            V w=cross(axis,u);
            float r=mix(r0,r1,powf(t,pinch));
            for(int j=0;j<ns;j++){
                float a=tau*j/ns, q=a+phase+twist*t+.06f*sinf(6*t+phase+3*a);
                float lobes=.48f*sinf(q*5+2*t)+.31f*sinf(q*9-3*t)+.22f*cosf(q*13+.4f);
                float slit=.5f+.5f*sinf(q*27+sinf(5*q+6*t)+3*sinf(3*q));
                float groove=.15f*powf(slit,5);
                float gain=1+rib*(lobes-groove);
                V e=u*cosf(a)+w*sinf(a);
                float light=1+min(rib*3,1.f)*(.49f*lobes-3.9f*groove+.16f*sinf(79*q));
                int k=put(p[i]+e*(r*gain),e,c*max(.16f,light));
                if(i){
                    int h=j==0?k+ns-1:k-1;
                    quad(h-ns,k-ns,k,h,mat);
                }
            }
        }
        if(rib>.04f){
            for(int i=0;i<=last;i++)for(int j=0;j<ns;j++){
                int k=start+i*ns+j;
                V du=v[start+i*ns+(j+1)%ns].p-v[start+i*ns+(j+ns-1)%ns].p;
                V dv=v[i==last?k:k+ns].p-v[i?k-ns:k].p;
                v[k].n=unit(mix(v[k].n,unit(cross(du,dv)),.72f));
            }
        }
        for(int j=1;j<ns-1;j++){
            tri(start,start+j+1,start+j,mat);
            int k=start+ns*last;
            tri(k,k+j,k+j+1,mat);
        }
    }
    void stick(V a,V b,float ra,float rb,V col,int ns=5,int mat=BARK){
        tube({a,b},ra,rb,col,ns,0,0,mat);
    }
    void oval(V p,V axis,float r,V col,int N=7,int K=4,int mat=FRUIT,float flex=0){
        V d=unit(axis),u=unit(cross(d,abs(d.x)>.8f?Y:X)),w=cross(d,u);
        int s=put(p-axis,-d,col*.74f,flex);
        for(int i=1;i<K;i++){
            float a=pi*i/K;
            for(int j=0;j<N;j++){
                float b=tau*j/N;
                V e=(u*cosf(b)+w*sinf(b))*sinf(a);
                int k=put(p-axis*cosf(a)+e*r,unit(e*len(axis)-d*(r*cosf(a))),col*(1-.19f*cosf(a)),flex);
                int h=j?k-1:k+N-1;
                if(i==1)tri(s,k,h,mat);else quad(h-N,k-N,k,h,mat);
            }
        }
        int k=put(p+axis,d,col*1.08f,flex);
        for(int j=0;j<N;j++)tri(k-N+j,k-N+(j+1)%N,k,mat);
    }
};
constexpr V white={1,1,1};
float sq(float x){return x*x;}
float fract(float x){return x-floorf(x);}
float rnd(int i){return (hash32(i)>>8)/16777216.f;}
float noise(float x,float y){
    int i=int(floorf(x)),j=int(floorf(y));float a=smooth(x-i),b=smooth(y-j);
    auto h=[](int i,int j){return float(hash32(unsigned(i)*712393U+unsigned(j)*9137U)>>8)/16777216.f;};
    return mix(mix(h(i,j),h(i+1,j),a),mix(h(i,j+1),h(i+1,j+1),a),b);
}
float fb(float x,float y){
    return .49f*noise(x,y)+.28f*noise(2.13f*x,2.13f*y)+.14f*noise(4.6f*x,4.6f*y)+.09f*noise(10.5f*x,10.5f*y);
}
float dist(float x,float y){return sqrtf(x*x+y*y);}
enum Material {Clay=11,Stone,Floor,Wax,Metal,Ash,Charcoal,Wick,Redtip,Timber,Oil,Gold,
               Glow,Bark,Flax,Ember,Black,Window,Iron,Plaster};
template<typename F> void patch(Mesh &m,int nx,int ny,int mat,F sample){
    int base=m.v.size();
    for(int i=0;i<=ny;i++)for(int j=0;j<=nx;j++){
        auto v=sample(float(j)/nx,float(i)/ny);
        int k=m.put(v.p,v.n,v.c,v.flex);
        if(i&&j)m.quad(k-nx-2,k-nx-1,k,k-1,mat);
    }
    for(int i=0;i<=ny;i++)for(int j=0;j<=nx;j++){
        int k=base+i*(nx+1)+j;
        auto &v=m.v[k];
        V d=m.v[k+(j<nx)].p-m.v[k-(j>0)].p;
        V e=m.v[k+(i<ny)*(nx+1)].p-m.v[k-(i>0)*(nx+1)].p;
        v.n=unit(cross(d,e));
    }
}

void box(Mesh &m,V o,V a,V b,V c,V color,int mat){
    auto face=[&](V u,V v,V r){
        int s=m.v.size();
        for(int j:{-1,1})for(int i:{-1,1})m.put(o+(r+u*i+v*j)*.5f,unit(r),color);
        m.quad(s,s+1,s+3,s+2,mat);
    };
    face(a,b,c);face(-a,b,-c);face(c,a,b);face(-c,a,-b);face(b,c,a);face(-b,c,-a);
}
void plank(Mesh &m,V o,V extent,V c,int k=Stone){box(m,o,X*extent.x,Y*extent.y,Z*extent.z,c,k);}

#include <embree4/rtcore.h>
#include <memory>
#include <omp.h>
struct Contact{float t;V p,n,color;float foam;int mat;};
RTCDevice device=nullptr;
struct Rays{
    RTCScene scene=nullptr;
    Mesh *mesh=nullptr;
    ~Rays(){reset();}
    void reset(){if(scene){rtcReleaseScene(scene);scene=nullptr;}}
    void bind(Mesh &m,bool changing){
        reset();mesh=&m;
        if(m.f.empty())return;
        scene=rtcNewScene(device);
        if(changing)rtcSetSceneBuildQuality(scene,RTC_BUILD_QUALITY_LOW);
        auto g=rtcNewGeometry(device,RTC_GEOMETRY_TYPE_TRIANGLE);
        rtcSetSharedGeometryBuffer(g,RTC_BUFFER_TYPE_VERTEX,0,RTC_FORMAT_FLOAT3,m.v.data(),0,sizeof(Vertex),m.v.size());
        rtcSetSharedGeometryBuffer(g,RTC_BUFFER_TYPE_INDEX,0,RTC_FORMAT_UINT3,m.f.data(),0,sizeof(Face),m.f.size());
        rtcCommitGeometry(g);rtcAttachGeometry(scene,g);rtcReleaseGeometry(g);
        rtcCommitScene(scene);
    }
    void hit(V p,V d,Contact &h)const{
        if(!scene)return;
        RTCRayHit q={};
        q.ray={p.x,p.y,p.z,.00008f,d.x,d.y,d.z,0,h.t,~0u,0,0};
        q.hit.geomID=RTC_INVALID_GEOMETRY_ID;
        rtcIntersect1(scene,&q);
        if(q.hit.geomID==RTC_INVALID_GEOMETRY_ID)return;
        Face f=mesh->f[q.hit.primID];auto &v=mesh->v;
        Vertex a=v[f.a],b=v[f.b],c=v[f.c];
        float s=q.hit.u,t=q.hit.v,k=1-s-t;
        V n=unit(a.n*k+b.n*s+c.n*t);
        if(dot(d,n)>0)n=-n;
        h={q.ray.tfar,p+d*q.ray.tfar,n,a.c*k+b.c*s+c.c*t,
           a.flex*k+b.flex*s+c.flex*t,f.mat};
    }
    bool blocks(V p,V d,float limit)const{
        if(!scene)return false;
        RTCRay ray={p.x,p.y,p.z,.00044f,d.x,d.y,d.z,0,limit,~0u,0,0};
        rtcOccluded1(scene,&ray);return ray.tfar<0;
    }
};
