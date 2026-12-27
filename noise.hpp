#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
using namespace std;

constexpr float pi=3.141592654f, rad=pi/180;
struct V {
    float x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(V b)const{return {x*b.x,y*b.y,z*b.z};}
    V operator*(float b)const{return {x*b,y*b,z*b};}
    V operator/(float k)const{return *this*(1/k);}
    V cross(V b) const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    float dot(V b)const{return x*b.x+y*b.y+z*b.z;}
    V norm()const{return (*this)/sqrtf(max(1.e-24f,dot(*this)));}
    float Y()const{return .2126f*x+.7152f*y+.0722f*z;}
};
constexpr V white{1,1,1}, black{};
inline float sq(float x){return x*x;}
inline float sat(float x){return min(1.f,max(0.f,x));}
inline float ease(float t){t=sat(t);return sq(t)*(3-2*t);}
inline float ramp(float l,float h,float t){return ease((t-l)/(h-l));}
template<typename T> inline T mix(T a,T b,float t){return a+(b-a)*t;}
inline V extinction(V d){return {expf(-d.x),expf(-d.y),expf(-d.z)};}
inline float prn(uint32_t k) {
    k ^= k >> 16; k *= 0x7feb352dU; k ^= k >> 15; k *= 0x846ca68bU; k ^= k >> 16;
    return int32_t(k)*(1.f/2147483648.f);
}
struct Field {
    uint32_t seed;
    static constexpr uint32_t A=0x9e3779b1U,B=0x5f356495U,C=0x29c58b3bU;
    float pixel(uint32_t x,uint32_t y)const{return prn(x*A+y*B+seed);}
    static float plane(uint32_t k,float u,float v){
        return mix(mix(prn(k),prn(k+A),u),mix(prn(k+B),prn(k+B+A),u),v);
    }
    float n(float x,float y) const{
        int a=int(floorf(x)),b=int(floorf(y));
        return plane(a*A+b*B+seed,ease(x-a),ease(y-b));
    }
    float n(V p) const{
        int a=int(floorf(p.x)),b=int(floorf(p.y)),c=int(floorf(p.z));
        float u=ease(p.x-a),v=ease(p.y-b);
        uint32_t k=a*A+b*B+c*C+seed;
        return mix(plane(k,u,v),plane(k+C,u,v),ease(p.z-c));
    }
    float fb(float x,float y,int layers,float gain=.51f) const{
        float f=0,amp=1;
        for(int i=0;i<layers;i++){
            f+=amp*n(x,y);
            float q=x*1.57f+y*1.31f+18.07f;
            y=y*1.57f-x*1.31f-3.7f; x=q; amp*=gain;
        }
        return f;
    }
};
