// Pinhole rasterizer. Units are metres. Light-space and view-space depth.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
using namespace std;
using B=uint8_t;
struct V{float x,y,z;};
struct Tri{V v[3];V c;};
static float clamp1(float a){return clamp(a,0.f,1.f);}
static B col(float n){return (B)clamp(n,0.f,255.f);}
static float lattice(unsigned x,unsigned y){
 unsigned n=x*77381u+y*505979u;
 n^=n>>13;n*=3457991u;n^=n>>12;
 return float(n&65535)/65535-.5f;
}
static float noise(float x,float y){
 float a=floorf(x),b=floorf(y);
 float s=x-a,t=y-b;
 int i=int(a),j=int(b);
 return (lattice(i,j)*(1-s)+lattice(i+1,j)*s)*(1-t)+(lattice(i,j+1)*(1-s)+lattice(i+1,j+1)*s)*t;
}
static const int M=3072;
template<bool sun>
static void raster(const Tri* tris,int n,float *depth,const float *shadow,B*image,int W,int H,float f,float pitch,float d){
 float c=cosf(pitch),s=sinf(pitch);
 for(int it=0;it<n;it++){
  const Tri &t=tris[it];V q[3];
  bool hidden=false;
  for(int j=0;j<3;j++){
   const V &p=t.v[j];
   if(sun)q[j]={M/2+(p.x+.88f*p.z)*18,M/2+(p.y+.52f*p.z)*18,p.z};
   else{
    float z=d+s*p.y-c*(p.z-4.72f);
    if(z<=.01f){hidden=true;break;}
    q[j]={W*.5f+p.x*f/z,H*.5f-(c*p.y+s*(p.z-4.72f))*f/z,1/z};
   }
  }
  if(hidden)continue;
  auto a=q[0],b=q[1],e=q[2];
  float det=(b.x-a.x)*(e.y-a.y)-(b.y-a.y)*(e.x-a.x);
  if(fabsf(det)<1.e-5f)continue;
  float inv=1/det;
  int x0=max(0,(int)floorf(min({a.x,b.x,e.x}))),x1=min(W-1,(int)ceilf(max({a.x,b.x,e.x})));
  int y0=max(0,(int)floorf(min({a.y,b.y,e.y}))),y1=min(H-1,(int)ceilf(max({a.y,b.y,e.y})));
  if(x1<x0)continue;
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
   float u=((x+.5f-a.x)*(e.y-a.y)-(y+.5f-a.y)*(e.x-a.x))*inv;
   float v=((y+.5f-a.y)*(b.x-a.x)-(x+.5f-a.x)*(b.y-a.y))*inv;
   float w=1-u-v;
   if(min({u,v,w})<-.00004f)continue;
   int key=x+y*W;
   float z=w*a.z+u*b.z+v*e.z;
   if(z<=depth[key])continue;
   depth[key]=z;
   if(sun)continue;
   auto P=t.v[0],Q=t.v[1],R=t.v[2];
   w*=a.z/z;u*=b.z/z;v*=e.z/z;
   float X=w*P.x+u*Q.x+v*R.x,Y=w*P.y+u*Q.y+v*R.y,Z=w*P.z+u*Q.z+v*R.z;
   int i=int(M/2+(X+.88f*Z)*18),j=int(M/2+(Y+.52f*Z)*18);
   float k=(i>=0&&j>=0&&i<M&&j<M&&shadow[i+j*M]>Z+.16f)?.62f:1.f;
   k*=.8f+.2f*clamp1(Z*.82f);
   float tex=0;
   if(d<600.f){
    X+=Y*.93f;Z+=Y*.14f;
    tex=20*noise(X*3,Z*3)+28*noise(X*20,Z*20)*clamp1(57/d)+30*noise(X*75,Z*75)*clamp1(21/d);
    tex*=clamp1(190/d);
   }
   if(Z<1.6f){k*=.94f+.087f*Z;}
   float fade=clamp1((1/z-48)/600)*clamp1(1800/d)*.62f;
   image[key*3]=col(k*(t.c.x+tex)*(1-fade)+fade*226);
   image[key*3+1]=col(k*(t.c.y+tex)*(1-fade)+fade*202);
   image[key*3+2]=col(k*(t.c.z+tex)*(1-fade)+fade*167);
  }
 }
}
extern "C" void cast(Tri*t,int n,float*shadow){raster<true>(t,n,shadow,nullptr,nullptr,M,M,1,0,0);}
extern "C" void project(Tri*t,int n,float*shadow,B*im,int W,int H,float f,float pitch,float d){
 vector<float> z(W*H,0.f);
 raster<false>(t,n,z.data(),shadow,im,W,H,f,pitch,d);
}
