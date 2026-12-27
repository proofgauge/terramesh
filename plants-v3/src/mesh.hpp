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
    struct Lamina {size_t start,end; V origin; float current,target;};
    vector<Lamina> leaves;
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
                if(rib>.26f)groove*=.96f+.67f*sinf(4*q+3*t+.89f*sinf(9*t+q));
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
    // A blade is a folded, cambered strip with a tapered tip.
    // side runs from the midvein towards the left margin.
    void blade(V p,V delta,V side,V arch,float width,V col,int mat,int steps=3,
               float fold=.22f,float flex=.01f,float shape=.7f,float curl=0){
        side=unit(side-unit(delta)*dot(side,unit(delta)));
        V n=unit(cross(delta+arch*4,side));
        int base=put(p,n,col*.56f,0),last=base;
        for(int i=1;i<=steps;i++){
            float t=float(i)/(steps+1);
            V a=delta+arch*(4-8*t),s=unit(side+cross(unit(a),side)*(curl*t));
            n=unit(cross(a,s));
            float b=.5f*width*powf(sinf(pi*t),shape);
            V mid=p+delta*t+arch*(4*t*(1-t)),rise=n*(b*fold);
            V cc=col*(.72f+.41f*t);
            int k=put(mid-s*b+rise,unit(n+s*fold),cc,flex*t);
            if(steps==1){
                put(mid+s*b+rise,unit(n-s*fold),col*1.06f,flex*t);
                tri(base,k,k+1,mat);
            }else{
                put(mid,n,cc*1.2f,flex*t);
                put(mid+s*b+rise,unit(n-s*fold),cc*.96f,flex*t);
                if(i==1){tri(base,k,k+1,mat);tri(base,k+1,k+2,mat);}
                else for(int j=0;j<2;j++)quad(last+j,k+j,k+j+1,last+j+1,mat);
            }
            last=k;
        }
        int tip=put(p+delta,unit(cross(delta-arch*4,side)),col*1.16f,flex);
        tri(last,tip,last+1,mat);
        if(steps>1)tri(last+1,tip,last+2,mat);
        if(mat==OLIVE && steps>=5){
            int previous=0;
            for(int j=0;j<=steps;j++){
                float t=float(j)/(steps+1);
                Vertex a=v[j==0?base:base+2+(j-1)*3];
                V mid=a.p+a.n*.00009f;
                V margin=side*(.00025f*(1-.81f*t));
                V tint=mix(a.c,rgb(0xced8b8),.32f-.22f*t);
                int k=put(mid-margin,a.n,tint,a.flex);
                put(mid+margin,a.n,tint,a.flex);
                if(j)quad(previous,k,k+1,previous+1,mat);
                previous=k;
            }
        }
    }
};
struct Instance {int mesh; V base; float yaw,scale;};
struct Model {
    vector<Mesh> part;
    vector<Instance> nodes;
    float scale=1, height;
    string name,season;
    float age;
    int lod;
    unsigned seed;
    Model(string id,float yr,float h,string ss,unsigned key,int detail):
        height(h),name(id),season(ss),age(yr),lod(detail),seed(key) {
        part.reserve(128);part.emplace_back();nodes.push_back({0,{},0,1});
    }
    void place(int m,V p,float a,float size=1){nodes.push_back({m,p,a,size});}
    void dimensionLeaves(){
        if(name!="fig" && name!="olive")return;
        // Apply dimensions in world metres after the whole-tree height fit.
        for(int i=0;i<2;i++){
            for(auto &mesh:part)for(auto &b:mesh.leaves){
                float factor=b.target/(scale*b.current);
                for(size_t k=b.start;k<b.end;k++){
                    auto& v=mesh.v[k];
                    v.p=b.origin+(v.p-b.origin)*factor;
                    v.flex*=factor;
                }
                b.current*=factor;
            }
            fit();
        }
    }
    void fit(){
        vector<float> maxz;
        for(auto &m:part){
            float z=0;
            for(auto &v:m.v)z=max(z,v.p.z);
            maxz.push_back(z);
        }
        float top=0;
        for(auto i:nodes)top=max(top,i.base.z+i.scale*maxz[i.mesh]);
        if(top<=0)throw runtime_error("empty plant");
        scale=height/top;
    }
};
