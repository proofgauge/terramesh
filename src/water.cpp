#include "site.hpp"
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
    bool blocks(V p,V d)const{
        if(!scene)return false;
        RTCRay ray={p.x,p.y,p.z,.00044f,d.x,d.y,d.z,0,90,~0u,0,0};
        rtcOccluded1(scene,&ray);return ray.tfar<0;
    }
};

struct Image:Site{
    Rays world,actors,waveset;
    V sun,skyTop,horizon,solar,ambient,toward,right,up;
    float t=0;
    Image(Request r):Site(r){
        world.bind(solid,false);
        toward=unit(cam.at-cam.o);right=unit(cross(toward,Z));up=cross(right,toward);
        float a=atan2f(toward.y,toward.x)+.187f;
        sun=r.dusk?unit(ray(a)+Z*.107f):unit(ray(a+1.26f)+Z*1.233f);
        skyTop=r.dusk?V{.138f,.183f,.289f}:V{.069f,.239f,.489f};
        horizon=r.dusk?V{1.57f,.591f,.195f}:V{.796f,.893f,1.05f};
        solar=r.dusk?V{1.92f,.914f,.34f}:V{1.49f,1.379f,1.18f};
        ambient=r.dusk?V{.281f,.311f,.402f}:V{.456f,.552f,.704f};
        if(r.kind==Rain){
            skyTop=skyTop*.54f;solar=solar*.135f;horizon=horizon*.67f;
            ambient=ambient*.65f;
        }
        if(r.kind==Lake&&!r.dusk){
            sun=unit(ray(a)+Z*.173f);horizon={1.4f,1.22f,1.03f};
        }
    }
    V atmosphere(V d)const{
        float h=max(0.f,d.z),mu=sat(dot(d,sun));
        float angle=atan2f(d.x,d.y);
        V sky=mix(horizon,skyTop,1-expf(-4.52f*h));
        float cloud=fb(angle*4+offset,h*26+11);
        sky=mix(sky,horizon,(r.kind==Rain?.83f:.69f)*smooth((cloud-.45f)*3.9f));
        float glow=1/(1+79*(1-mu));
        sky+=solar*(.53f*glow+1.23f*sq(glow)+4*smooth(1-(1-mu)*14213));
        if(r.kind!=Sea){
            for(int j=0;j<3;j++){
                float top=.155f-.031f*j-.081f*fb(angle*5,3*j+offset)+.027f*cosf(7*angle+j*1.56f)+.009f*noise(61*angle,7*j);
                if(r.kind==Lake)top*=.81f;
                V hill=mix(V{.058f,.096f,.107f},horizon,.128f+.19f*(2-j)+.093f*fb(21*angle,36*h));
                if(d.z<top)sky=hill;
            }
        }
        if(r.kind==Rain){
            float curtain=fb(angle*23-t*.087f+h*3.2f,1.61f*h+t*.19f);
            sky=mix(sky,horizon,.35f+.52f*curtain);
        }
        return sky;
    }
    float light(V p)const{
        return (world.blocks(p,sun)||actors.blocks(p,sun))?.06f:1.f;
    }
    V dry(const Contact &a,V d,bool reflection=false)const{
        if(a.mat<0)return atmosphere(d);
        V p=a.p,n=a.n,c=a.color;
        float wet=0,gloss=0;
        if(a.mat==Drop)return mix(atmosphere(d-n*(2*dot(n,d))),white,.34f)*1.36f;
        if(a.mat==Sand||a.mat==Clay||a.mat==Floor||a.mat==Stone||a.mat==Pot){
            float freq=r.kind==Vessel?34/radius:79;
            float detail=fb(p.x*freq+p.z*freq,p.y*freq);
            float broad=fb(2.3f*p.x+.7f*p.z,2.8f*p.y+1.1f*p.z);
            if(a.mat==Sand){
                c=rgb(0xc09a61)*(.51f+.72f*broad+.31f*detail);
                wet=smooth(2.97f+crossShore(p.x,p.y)*1.12f+.276f*sinf(.67f*p.x+offset));
                if(r.kind==Lake)wet=smooth((.059f-p.z)*14);
                gloss=.189f*wet;
            }
            if(a.mat==Clay){
                float vein=sinf(p.z*43+p.x*.81f+3*broad);
                c=rgb(0x926742)*(.267f+.59f*broad+.68f*detail+.18f*vein);
                wet=smooth((.28f-p.z)*3.f);
            }
            if(a.mat==Floor){
                float j=floorf(p.y/.58f);
                float seam=min(.883f*abs(fract(p.x/.883f+j*.478f+.005f*noise(17*p.x,9*p.y))-.5f),
                    .58f*abs(fract(p.y/.58f+.005f*noise(12*p.x,17*p.y))-.5f));
                c=rgb(0x918b80)*(.53f+.57f*detail+.31f*broad)*(.38f+.62f*smooth(79*seam));
                wet=.38f+.62f*smooth(1-p.z*90+detail*.36f);
                gloss=.16f*wet;
            }
            if(a.mat==Stone){
                c=c*(.39f+.69f*detail+.49f*broad);
                if(r.kind!=Vessel)wet=smooth((.152f-p.z)*7);
                else c=c*(.54f+.46f*smooth(dist(p.x,p.y)/radius*.98f));
            }
            if(a.mat==Pot){
                float z=a.foam;
                c=c*(.67f+.44f*detail+.116f*sinf(z*190.f)+.15f*broad);
                if((abs(z-.13f)<.019f||abs(z+.179f)<.014f||abs(z-.063f)<.006f)&&z>-.34f)c=c*.42f;
                wet=.7f*smooth(.3f-z*24);
                gloss=.043f;
            }
            c=c*(1-.625f*wet);
            if(!reflection)n=unit(n+V{detail-.5f,broad-.5f,0}*(a.mat==Clay?.66f:.24f));
        }
        if(a.mat<=7)c=c*.65f;
        if(a.mat==Float)c=c*(.73f+.54f*noise(p.x*21,p.y*126));
        if(a.mat==Body||a.mat==Fabric)gloss=a.mat==Body?.076f:.024f;
        float nl=dot(n,sun);
        float shadow=nl>0&&!reflection?light(p):1;
        float hemi=.38f+.55f*sat(n.z*.62f+.51f);
        if(a.mat==Fabric)hemi*=.87f+.187f*noise(330*p.x,360*p.z);
        if(a.mat==LEAF||a.mat==DRY||a.mat==SCALE)nl=max(nl,-nl*.212f);
        V result=c*(ambient*hemi+solar*(max(0.f,nl)*shadow));
        if(gloss>0){
            V refl=d-n*(2*dot(d,n));
            result+=atmosphere(refl)*(gloss*(.138f+.67f*sq(1-sat(-dot(d,n)))));
        }
        return result;
    }
    float coverage(float x,float y,float t,float depth,float base)const{
        float foam=base;
        if(r.kind==Sea){
            float lace=fb(x*8+t*.215f,y*9+.82f*t);
            float edge=smooth((.106f-depth)*11+1.31f*(lace-.5f));
            float tangle=fb(x*38+.19f*t,39*y+.32f*t);
            float cell=smooth((fb(13*x+.67f*t,17*y+t)-.416f)*9.4f);
            foam=sat((edge+foam)*(.11f+.66f*lace+.84f*cell)+1.73f*(tangle-.5f)*(edge+foam));
            foam=sat(foam+.126f*smooth((.03f-depth)*41))*(.37f+.63f*smooth(depth*86));
            foam*=.41f+.59f*smooth(r.wind*.39f);
        }
        if(r.kind==Vessel||r.kind==Rain)foam=0;
        if(r.kind==River){
            float a=x-2.07f,b=y-(bank(2.07f,-1)+3.72f);
            float radius=dist(a,b);
            float swirl=sin(19*radius+3*atan2f(b,a)+4*r.speed*t);
            float curl=smooth(1-radius*.89f);
            float detritus=noise(23*(x-t*r.speed),31*y);
            foam=foam*detritus*.67f+.36f*curl*smooth(9*(swirl-.79f))*detritus;
        }
        return sat(foam);
    }
    V surface(Contact hit,V d)const{
        V p=hit.p,n=hit.n;
        if(n.z<0)n=Z;
        float far=smooth((hit.t-9)/40);
        float fine=r.kind==Rain?.014f:r.kind==Lake?.007f:r.kind==Vessel?.004f:r.kind==Sea?.034f:.023f;
        float s=r.kind==Vessel?88/radius:39;
        float x=p.x,y=p.y;
        float a=s*x-t*1.69f,b=s*y+t*1.14f;
        n=unit(n+V{noise(a,b)-.5f,noise(a+19,b+37)-.5f,0}*(fine*(1-far)));
        float noV=sat(-dot(n,d));
        V out=unit(d+n*(2*noV));out.z=max(.009f,out.z);
        V o=p+Z*.0007f;
        Contact ref={175,{},{},{},0,-1};
        if(r.kind!=Sea){
            world.hit(o,out,ref);actors.hit(o,out,ref);
        }
        V env=dry(ref,out,true);
        float fresnel=.0204f+.9796f*powf(1-noV,5);
        float depth=max(.001f,p.z-bed(x,y));
        float scatter=1.2f;
        if(r.kind==River||r.kind==Wade)scatter=3.3f+8*r.silt;
        if(r.kind==Vessel)scatter=.38f/radius;
        if(r.kind==Rain)scatter=17;
        float distance=depth/max(.42f,sqrtf(.438f+.562f*sq(noV)));
        float trans=expf(-scatter*distance);
        V bedColor={};
        if(trans>.01f){
            V under=d*.75f+n*(.75f*noV-sqrtf(.4375f+.5625f*noV*noV));
            Contact floor={120,{},{},{},0,-1};
            world.hit(p,under,floor);actors.hit(p,under,floor);
            if(floor.mat!=-1){
                bedColor=dry(floor,under,true);
                trans=expf(-scatter*floor.t);
            }else trans=0;
        }
        float lit=light(o);
        V tint=pigment();
        if(r.kind==River||r.kind==Wade){
            float clay=fb(x*.59f-t*r.speed*.58f,y*1.304f);
            tint=tint*(.592f+.61f*clay);
        }
        if(r.kind==Sea)tint=mix(V{.039f,.331f,.286f},V{.018f,.126f,.201f},smooth(depth*.55f));
        V scatterLight=ambient*.617f+solar*(lit*(.17f+.46f*sat(dot(n,sun))));
        V below=mix(tint*scatterLight,bedColor*(.74f+.32f*lit),trans);
        if(r.kind==Vessel)fresnel=.124f+.876f*powf(1-noV,3);
        if(r.kind==Rain)fresnel=.23f+.77f*powf(1-noV,3);
        if(r.kind==River||r.kind==Wade){
            float veins=fb(1.81f*x-.88f*t*r.speed,4.42f*y+.99f*sinf(x*.86f-t*.38f));
            below=below*(.88f+.21f*veins);
        }
        V color=mix(below,env,min(.96f,fresnel));
        if(r.kind==Vessel){
            float window=smooth((.19f-abs(out.x+.055f))*16)*smooth((out.z-.31f)*10);
            float gain=r.style==2?.56f:1.f;
            color+=mix(white,horizon,.39f)*((.143f*window+.207f*sq(window)*sq(window))*gain);
        }
        float spark=1.f/(1.f+(1-sat(dot(out,sun)))*(r.kind==Sea?495.f:350.f));
        color+=solar*(lit*(1.05f*sq(spark)+.092f*spark));
        float foam=coverage(x,y,t,depth,hit.foam);
        return mix(color,(ambient*.6f+solar*.47f)*1.055f,sat(foam));
    }
    void setTime(float clock){
        t=clock;actors.reset();waveset.reset();
        update(t);actors.bind(moving,true);
        int nx=382,ny=298;
        if(r.kind==Rain){nx=476;ny=422;}
        if(r.kind==Vessel){nx=158;ny=158;}
        water.v.resize((nx+1)*(ny+1));
        if(water.f.empty())for(int i=0;i<ny;i++)for(int j=0;j<nx;j++){
            int a=i*(nx+1)+j;
            water.quad(a,a+1,a+nx+2,a+nx+1,Water);
        }
        #pragma omp parallel for
        for(int i=0;i<=ny;i++)for(int j=0;j<=nx;j++){
            float u=2.f*j/nx-1,v=2.f*i/ny-1;
            float x,y;
            switch(r.kind){
             case River:{
                float anchor=r.close?0:1;
                x=anchor+u*(6+sq(u)*(u<0?7:80));
                y=-.5f*r.width+2+v*(6+sq(v)*(v<0?7:r.width+1));
                break;
             }
             case Wade:x=u*(1.27f+sq(u)*24);y=v*(1.27f+sq(v)*25);break;
             case Lake:
             case Sea:x=u*(7+sq(sq(u))*156);y=-1+v*(6+sq(sq(v))*(v<0?1:175));break;
             case Vessel:x=u*radius*1.014f;y=v*radius*1.014f;break;
             default:x=u*(2.41f+sq(sq(u))*6);y=.28f+v*(2.563f+sq(sq(v))*(v<0?1.5f:8));break;
            }
            State st=eval(x,y,t);
            water.v[i*(nx+1)+j]={{x,y,st.z},{},white,st.foam};
        }
        #pragma omp parallel for
        for(int i=0;i<=ny;i++)for(int j=0;j<=nx;j++){
            auto &v=water.v;int k=i*(nx+1)+j;
            V u=v[k+(j<nx)].p-v[k-(j>0)].p;
            V w=v[k+(i<ny)*(nx+1)].p-v[k-(i>0)*(nx+1)].p;
            v[k].n=unit(cross(u,w));
        }
        waveset.bind(water,true);
    }
    V trace(V d,int &mask)const{
        Contact h={270,{},{},{},0,-1};
        world.hit(cam.o,d,h);actors.hit(cam.o,d,h);
        Contact w=h;
        waveset.hit(cam.o,d,w);
        if(w.mat==Water){
            V p=w.p;
            if((r.kind==Vessel&&dist(p.x,p.y)>radius*1.003f)||
               ((r.kind==River||r.kind==Wade)&&(p.y>bank(p.x,1)+.24f||p.y<bank(p.x,-1)-.24f))
               ||(r.kind==Rain&&p.y>8.82f))w=h;
        }
        mask=w.mat==Water;
        V color=mask?surface(w,d):dry(w,d);
        if(w.mat==-1&&d.z<0&&(r.kind==Lake||r.kind==Sea)){
            color=r.kind==Lake?mix(atmosphere(unit(V{d.x,d.y,-d.z})),horizon,.175f):mix(pigment(),horizon,.85f);mask=1;
        }
        float fog=r.kind==Rain?.063f:r.kind==Lake?.00121f:r.kind==Sea?.0023f:.00271f;
        if(r.kind!=Vessel&&w.mat!=-1)color=mix(color,horizon,1-expf(-fog*max(0.f,w.t-2.91f)));
        if(r.kind==Rain){
            float u=dot(d,right),v=dot(d,up);
            float streak=0;
            for(int i=0;i<4;i++){
                float s=37.1f+i*24.61f;
                float xx=(u-.113f*v)*s+offset;
                float yy=(v+t*(1.18f+i*.84f))*s*.253f;
                unsigned id=hash32(unsigned(int(floorf(xx)))*28979u+unsigned(int(floorf(yy)))*8451u);
                float a=abs(fract(xx)-rnd(id)), b=abs(fract(yy)-rnd(id+1));
                if(a<.071f&&b<.184f)streak+=smooth(1-a*15)*smooth(1-b*5.55f)*rnd(id+2);
            }
            color=mix(color,horizon,sat(streak*.247f));
        }
        if(w.mat==Water&&r.kind==Rain)color=color*.87f;
        if(r.kind==River&&w.mat==-1&&d.z<0){
            color=mix(pigment(),atmosphere(unit(V{d.x,d.y,-d.z})),.70f);mask=1;
        }
        return color*r.sky;
    }
    void render(int width,int height,int aa,uint8_t* out){
        float scale=tanf(cam.fov*pi/360)*2/width;
        #pragma omp parallel for schedule(dynamic,4)
        for(int j=0;j<height;j++)for(int i=0;i<width;i++){
            V color;int waterCount=0;
            for(int k=0;k<aa;k++){
                float u=(k+.5f)/aa,v=fract(k*.618034f+.5f*(1-(aa-1)*.618034f));
                V d=unit(toward+right*((i+u-.5f*width)*scale)+up*((.5f*height-j-v)*scale));
                int wet;color+=trace(d,wet);waterCount+=wet;
            }
            auto ldr=[&](float c){
                float x=max(0.f,c*(r.kind==Rain?.436f:r.kind==Sea?.489f:r.kind==Lake?.492f:.535f)/aa);
                float y=sat((x*(2.51f*x+.03f))/(x*(2.43f*x+.59f)+.14f));
                return uint8_t(.5f+255*powf(y,1/2.2f));
            };
            int k=4*(j*width+i);
            out[k]=ldr(color.x);out[k+1]=ldr(color.y);out[k+2]=ldr(color.z);out[k+3]=255*waterCount/aa;
        }
    }
};
unique_ptr<Image> app;
extern "C" void plantmesh(int id,int nv,int nf,float *v,int *f){
    auto &m=plants.tree[id];m.v.clear();m.f.clear();
    for(int i=0;i<nv;i++,v+=9)m.put({v[0],v[1],v[2]},{v[3],v[4],v[5]},{v[6],v[7],v[8]});
    for(int i=0;i<nf;i++,f+=4)m.tri(f[0],f[1],f[2],f[3]);
}
extern "C" void setup(Request *r,int threads){
    if(!device)device=rtcNewDevice(("threads="+to_string(threads)).c_str());
    omp_set_num_threads(threads);app.reset();app=make_unique<Image>(*r);
}
extern "C" void render(int w,int h,int aa,float t,uint8_t *dst){
    app->setTime(t);app->render(w,h,aa,dst);
}
extern "C" void field(int n,Box *bounds,float t,float *dst){
    auto &s=*app;
    #pragma omp parallel for
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        float x=bounds->x+j*bounds->dx/(n-1),y=bounds->y+i*bounds->dy/(n-1);
        State v=s.eval(x,y,t);float dep=v.z-s.bed(x,y);
        bool wet=dep>0;
        if(s.r.kind==Vessel)wet=dist(x,y)<s.radius;
        v.foam=wet?s.coverage(x,y,t,max(.001f,dep),v.foam):0;
        V pigment=s.pigment();
        if(s.r.kind==Sea)pigment=mix(V{.039f,.331f,.286f},V{.018f,.126f,.201f},smooth(dep*.55f));
        if(s.r.kind==River||s.r.kind==Wade)pigment=pigment*(.592f+.61f*fb(x*.59f-t*s.r.speed*.58f,y*1.304f));
        V tint=mix(pigment,white,v.foam);
        float* a=dst+8*(i*n+j);
        a[0]=v.z;a[1]=v.u;a[2]=v.v;a[3]=wet?1:0;
        a[4]=tint.x;a[5]=tint.y;a[6]=tint.z;a[7]=v.foam;
    }
}
