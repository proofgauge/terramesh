#pragma once
#include "margin.hpp"
#include <embree4/rtcore.h>
#include <omp.h>
#include <array>
struct Sun {
    int mode;
    V sun,key,fill,line,blue,mist;
    float t;
    explicit Sun(int m):mode(m){
        switch(m){
        case 0:
            sun=unit({.243f,1,.271f});key={3.6,2.422,1.073};fill={.466,.594,.654};
            line={1.79,1.27,.743};blue={.084,.346,.58};mist={.849,.726,.449};break;
        case 1:
            sun=unit({-.623,-.37,.871});key={2.167,1.972,1.614};fill={.473,.615,.837};
            line={1.31,1.373,1.341};blue={.033,.184,.526};mist={.605,.831,.91};break;
        case 2:
            sun=unit({-.537,-.86,.182});key={3.03,1.582,.748};fill={.387,.416,.599};
            line={1.941,.923,.423};blue={.049,.095,.28};mist={.84,.483,.342};break;
        default:
            sun=unit({.946,.491,.21});key={2.71,1.623,.997};fill={.316,.352,.542};
            line={1.553,.889,.714};blue={.098,.174,.422};mist={.702,.451,.396};
        }
    }
    V sky(V d)const{
        float y=d.z,x=atan2f(d.x,d.y),f=sat(dot(d,sun));
        for(int j=0;j<4;j++){
            float r=field(2.88f*x,12+j*5.6f,5);
            float top=.251f-.047f*j-.18f*r+.0141f*noise(43*x,j);
            if(y<top){
                float z=field(x*53,y*48,3);
                return mix(mist,fill*.481f,( .393f-.067f*j)*(.832f+.23f*z))*(.715f+.34f*f+.1f*z);
            }
        }
        float a=1-expf(-3.06f*max(y,0.f));
        V bg=mix(line,blue,a);
        float p=1.0f/max(.032f,y+.11f);
        float c=field(d.x*p*2.173f,d.y*p*1.112f,6);
        V cloud=mix(line,fill*.846f,ramp(.412f,.712f,c));
        bg=mix(bg,cloud,ramp(.449f,.654f,c)*.86f);
        return bg+key*(.14f*powf(f,9)+.29f*powf(f,93)+1.98f*powf(f,814)+3.7f*ramp(.999906f,.999958f,f));
    }
};
struct Info {V p,n,c;int mat;float dist;bool back;};
struct Frame {
    Landscape fieldset;
    RTCDevice device;
    RTCScene scene;
    RTCGeometry geom[6]{};
    Sun light;
    vector<V> base[2],wave[2];
    explicit Frame(int time):fieldset(time==3,false),light(time){
        device=rtcNewDevice("threads=4");
        scene=rtcNewScene(device);
        rtcSetSceneBuildQuality(scene,RTC_BUILD_QUALITY_LOW);
        rtcSetSceneFlags(scene,RTC_SCENE_FLAG_DYNAMIC);
        for(int j=0;j<6;j++){
            Mesh& m=*fieldset.layers[j];
            if(!m.f.size())continue;
            auto g=geom[j]=rtcNewGeometry(device,RTC_GEOMETRY_TYPE_TRIANGLE);
            if(j==3||j==4){
                rtcSetGeometryBuildQuality(g,RTC_BUILD_QUALITY_REFIT);
                for(auto& v:m.v){
                    base[j-3].push_back(v.p);
                    float phase=.69f*v.p.x+.427f*v.p.y+1.53f*v.p.z;
                    float power=v.flex*(j==3?.853f:1.26f);
                    wave[j-3].push_back({power*sinf(phase),power*cosf(phase),power*.29f});
                }
            }
            rtcSetSharedGeometryBuffer(g,RTC_BUFFER_TYPE_VERTEX,0,RTC_FORMAT_FLOAT3,m.v.data(),0,sizeof(Vertex),m.v.size());
            rtcSetSharedGeometryBuffer(g,RTC_BUFFER_TYPE_INDEX,0,RTC_FORMAT_UINT3,m.f.data(),0,sizeof(Face),m.f.size());
            rtcCommitGeometry(g);rtcAttachGeometryByID(scene,g,j);rtcReleaseGeometry(g);
        }
        rtcCommitScene(scene);
    }
    ~Frame(){rtcReleaseScene(scene);rtcReleaseDevice(device);}
    void step(int index){
        float a=tau*index/120.f;
        light.t=a;
        float c=cosf(a),s=sinf(a);
        if(!index)return;
        for(int k=0;k<2;k++)if(geom[k+3]){
            auto& m=*fieldset.layers[k+3];
            #pragma omp parallel for schedule(static)
            for(size_t i=0;i<m.v.size();i++){
                V b=wave[k][i];
                float x=b.x*(c-1)+b.y*s;
                m.v[i].p=base[k][i]+V{x,.31f*x,-.25f*x+b.z*s};
            }
            rtcUpdateGeometryBuffer(geom[k+3],RTC_BUFFER_TYPE_VERTEX,0);
            rtcCommitGeometry(geom[k+3]);
        }
        rtcCommitScene(scene);
    }
    bool hit(V o,V d,Info& h,float limit=200.f)const{
        RTCRayHit t{};
        t.ray={o.x,o.y,o.z,.00046f,d.x,d.y,d.z,0,limit,~0u,0,0};
        t.hit.geomID=RTC_INVALID_GEOMETRY_ID;
        rtcIntersect1(scene,&t);
        if(t.hit.geomID==RTC_INVALID_GEOMETRY_ID)return false;
        const auto& m=*fieldset.layers[t.hit.geomID];
        auto tri=m.f[t.hit.primID];
        auto a=m.v[tri.a],b=m.v[tri.b],c=m.v[tri.c];
        float x=t.hit.u,y=t.hit.v,z=1-x-y;
        h.dist=t.ray.tfar;h.p=o+d*h.dist;h.mat=tri.mat;
        h.c=a.c*z+b.c*x+c.c*y;
        h.n=unit(a.n*z+b.n*x+c.n*y);
        h.back=dot(d,h.n)>0;
        if(h.back)h.n=-h.n;
        return true;
    }
    bool blocked(V p,V d,float limit)const{
        RTCRay r={p.x,p.y,p.z,.0019f,d.x,d.y,d.z,0,limit,~0u,0,0};
        rtcOccluded1(scene,&r);
        return r.tfar<0;
    }
    V water(V p,V d,float sun)const{
        float a=light.t;
        float q=sinf(11*p.y+1.6f*p.x+a*2)+.421f*sinf(26*p.y-8*p.x+3*a);
        float u=field(p.x*2.6f+.163f*cosf(a),p.y*6.87f+.211f*sinf(a),3);
        V n=unit({(u-.53f)*.171f,.041f*q+.069f*(u-.51f),1});
        V r=unit(d-n*(2*dot(n,d)));r.z=abs(r.z);
        Info h;
        V reflection=hit(p,r,h,64)?h.c*(light.fill*.64f+light.key*(.31f*sat(dot(h.n,light.sun)))):light.sky(r);
        V bed=mix(rgb(0x206d74),rgb(0x5eafaa),u);
        V c=bed*(light.fill*.412f+light.key*(.417f*sun));
        float f=.08f+.83f*powf(1-sat(-dot(n,d)),3.4f);
        return mix(c,reflection,f)+light.key*(.736f*sun*powf(sat(dot(r,light.sun)),686));
    }
    V sample(V o,V d,int aa)const{
        Info h;
        if(!hit(o,d,h))return light.sky(d);
        V p=h.p,n=h.n,co=h.c;
        float sun=blocked(p,light.sun,63)?0:1;
        V total;
        if(h.mat==RIVER)total=water(p,d,sun);
        else{
            bool leaf=h.mat==LEAF||h.mat==DRY||h.mat==OLIVE||h.mat==PETAL;
            if(h.mat==SOIL||h.mat==STONE||h.mat==TRAIL){
                float k=field(21*p.x+27*p.z,25*p.y,3),m=noise(p.x*193,p.y*219);
                float crease=ramp(.17f,.072f,k);
                co=co*(.483f+.756f*k+.39f*m-.25f*crease);
                n=unit(n+V{k-.5f,m-.5f,0}*.34f);
                if(fieldset.dry){
                    float a=p.x*3.57f+noise(12*p.x,15*p.y)*.23f;
                    float b=p.y*4.17f+noise(9*p.y,p.x*14)*.141f;
                    float d1=4,d2=5;
                    for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++){
                        float u=floorf(a)+i,v=floorf(b)+j;
                        float dist=sq(a-u-noise(u,v))+sq(b-v-noise(u,v,7));
                        if(dist<d1){d2=d1;d1=dist;}else d2=min(d2,dist);
                    }
                    co=co*(.54f+.46f*ramp(0,.082f,d2-d1));
                }
            }
            if(h.mat==BARK || h.mat==SPINE){
                float x=(abs(n.y)>abs(n.x)?p.x:p.y)*32;
                float a=field(x,p.z*6,3),b=noise(x*3+2*a,p.z*43);
                co=co*(.37f+.937f*a+.345f*b);
                n=unit(n+V{b-.5f,a-.5f,0}*.52f);
            }
            if(h.mat==SNAKE){
                float k=sin(122*p.x+39*p.y+76*p.z);
                co=co*(.84f+.44f*ramp(-.58f,.13f,k));
                co=mix(co,V{.486f,.361f,.197f},.72f*ramp(.1f,-.759f,n.z));
            }
            if(h.mat==OLIVE&&h.back)co=co+V{.184,.192,.164};
            float overhead=blocked(p+n*.001f,unit(Z+V{.477f,.219f,0}),2.1f)?.63f:1;
            float nd=dot(n,light.sun);
            V sky=light.fill*((.417f+.38f*n.z)*overhead);
            V bounce=V{.142,.102,.05}*(1-n.z);
            V pass=leaf?V{.67f,.754f,.261f}*sat(-nd):V{};
            float diffuse=sat(nd);
            float gloss=powf(sat(dot(n,unit(light.sun-d))),leaf?34:18);
            total=co*(sky+bounce+light.key*sun*(W*diffuse+pass));
            if(h.mat==SNAKE)total+=co*.297f;
            if(h.mat==FRUIT)total+=co*.414f;
            if(h.mat==LEAF&&h.dist<4)total=total*(.853f+.243f*noise(p.x*402+p.z*391,p.y*506));
            total+=light.key*(gloss*sun*(leaf?.057f:h.mat==SNAKE?.095f:.014f));
        }
        float density=light.mode==1?.0052f:light.mode==3?.019f:.015f;
        float view=powf(sat(dot(d,light.sun)),9);
        float air=1-expf(-max(0.f,h.dist-1.6f)*density);
        V fog=light.mist*(.635f+.303f*view);
        if(h.dist>24 && d.z>-.208f)air=mix(air,.948f,ramp(24,43,h.dist));
        total=mix(total,fog,air);
        if(light.mode!=1&&light.mode!=3&&view>.03f&&h.dist>3){
            float t=h.dist*(aa+.5f)*.25f;
            if(!blocked(o+d*t,light.sun,43))total+=light.key*(view*min(.144f,h.dist*.0052f));
        }
        return total;
    }
};
