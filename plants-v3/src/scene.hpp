#pragma once
#include "plant.hpp"
#include <deque>
#include <memory>
struct Camera {
    V eye,dir,right,up;
    float focal;
    int w,h;
    bool ortho;
    Camera(V eye,V look,float span,int w,int h,bool ortho=false):
        eye(eye),dir(unit(look-eye)),right(unit(cross(dir,Z))),up(cross(right,dir)),
        focal((ortho?1:len(eye-look))*h/span),w(w),h(h),ortho(ortho){}
    V project(V p)const{
        V q=p-eye;
        float z=dot(q,dir), k=ortho?focal:focal/max(z,.001f);
        return {w*.5f+k*dot(q,right),h*.5f-k*dot(q,up),z};
    }
    V view(float x,float y)const{
        return dir+right*((x-w*.5f)/focal)+up*((h*.5f-y)/focal);
    }
};
struct Object {
    Model *m;V at;float yaw,s,force;
};
struct Scene {
    deque<Model> data;
    vector<Object> objects;
    float wind;V offset;float direction;
    V center{},shadowCenter{};
    float span=1,dist=3,azimuth=.15f,tilt=.085f,extent=1;
    bool field=false;
    Scene(float wind,V offset,float direction):wind(wind),offset(offset),direction(direction){}
    Model *plant(string id,float age,float h,string ss,int seed,int lod){
        data.push_back(build(id,age,h,ss,seed,lod));return &data.back();
    }
    void add(Model *m,V p={},float angle=0,float s=1,float force=1){
        objects.push_back({m,p,angle,s,force});
    }
    Camera camera(int W,int H){
        V eye=center+(V{sinf(azimuth),-cosf(azimuth),0}*cosf(tilt)+Z*sinf(tilt))*dist;
        return Camera(eye,center,span,W,H);
    }
    void person(V p){
        auto& a=data.emplace_back("scale",0,1.7,"",0,0);
        Mesh& m=a.part[0];
        V col=rgb(0x82503a);
        m.oval(Z*1.582f,Z*.118f,.085f,col,14,8,MATTE);
        m.stick(Z*1.37f,Z*1.52f,.061,.052,col,10,MATTE);
        m.oval(Z*1.16f,Z*.315f,.151f,col,16,9,MATTE);
        m.oval(Z*.913f,Z*.174f,.148f,col,16,9,MATTE);
        for(float s:{-1.f,1.f}){
            V sh={s*.166f,0,1.365f},el={s*.222f,-.029f,1.084f},wr={s*.24f,-.071f,.82f};
            m.stick(sh,el,.071,.047,col,9,MATTE);
            m.oval(sh,Z*.062f,.066f,col,9,6,MATTE);
            m.stick(el,wr,.049,.032,col,9,MATTE);
            m.oval(wr-Z*.063f,Z*.083f,.033f,col,8,5,MATTE);
            V hip={s*.074f,0,.889f},knee={s*.092f,-.04f,.491f},ank={s*.116f,.053f*s,.088f};
            m.stick(hip,knee,.094,.065,col,10,MATTE);
            m.stick(knee,ank,.069,.042,col,10,MATTE);
            m.oval(ank-V{0,.057f,.031f},Y*.121f,.055f,col,10,6,MATTE);
        }
        add(&a,p,-.39f,1,0);
    }
    // Ground cover is three-dimensional. Bare patches leave visible sun flecks.
    void understory(int count,V mid,V range,int seed,bool flowers){
        RNG r{unsigned(seed)};
        auto& grass=data.emplace_back("dry_grass",0,.16f,"",seed,1);
        for(int j=0;j<15;j++){
            Mesh& m=grass.part.emplace_back();
            V col=mix(rgb(0x949242),rgb(0xd1a862),r());
            for(int k=0;k<14;k++){
                float a=r.angle();
                V e=ray(a),p=r.disk(.13f),d=e*r(.021,.106)+Z*r(.034,.165);
                m.blade(p,d,cross(e,Z),Z*.026f,r(.007,.023),col*r(.51,1.33),DRY,1,.27,.005);
            }
            if(j==7 && flowers){
                m.stick({},Z*.23f,.0022,.001,rgb(0x969236),3);
                flower(m,Z*.23f,.024f,rgb(0xef4021),r,2,true);
            }
        }
        for(int i=0;i<count;i++){
            V p=mid+V{r(-1,1),r(-1,1),0}*range;
            float f=.59f+.21f*sinf(2*p.x+cosf(p.y))+.17f*sinf(p.y*3+sin(p.x*2));
            grass.place(1+r.pick(15),p,r.angle(),f*r(.23f,1.71f));
        }
        add(&grass);
        auto& rocks=data.emplace_back("stone",0,.2,"",seed,1);
        for(int k=0;k<count/6;k++){
            V p=mid+V{r(-1,1),r(-1,1),0}*range;
            float sz=.014f+.104f*powf(r(),4);
            rocks.part[0].oval(p,Z*(sz*.48f),sz,rgb(0xbf9c77)*r(.67,1.24),5,3,STONE);
        }
        add(&rocks,{},0,1,0);
    }
    void orchard(int seed,int level=-1){
        field=true;RNG r{unsigned(seed)};
        for(int j=0;j<5;j++)for(int i=0;i<6;i++){
            V p={(i-2.5f)*6.4f,6.48f*j,0};p+=r.disk(.87);
            int lod=level>=0?level:j==0?1:2;
            auto a=plant("olive",r(143,795),r(4.36,5.72),"spring",seed+73*j+i,lod);
            add(a,p,r.angle());
        }
        center={.06f,5.4f,2.53f};span=8.7f;dist=16.2f;azimuth=.051f;tilt=-.034f;
        shadowCenter={0,5,0};extent=36;
        understory(32000,{0,4,0},{13,13,0},seed+5,true);
    }
    void wheatfield(int seed){
        field=true;RNG g{unsigned(seed)};
        for(int j=0;j<8;j++){
            auto a=plant("wheat",1,g(.89,1.11),"summer",seed+j,j<2?0:j<5?1:2);
            for(int i=0;i<22;i++){
                V p={g(-3.2f,3.2f),g(j<2?-.92f:.42f,j<2?.42f:4.5f),0};
                // Two weighted swaths of lodged grain and a narrow, irregular break.
                float u=p.x+.142f*sinf(p.y*3.14f);
                float w=p.y+.23f*cosf(3.68f*p.x);
                float pit=min(hypotf((u+.51f)/.631f,(w-.63f)/.419f),
                              hypotf((u-.91f)/.58f,(w-.12f)/.52f));
                float lane=abs(u-.196f-.119f*w);
                float s=g(.913f,1.074f);
                float tilt=g(-.006f,.006f);
                if(lane<.126f)continue;
                if(pit<1.24f){
                    if(pit<.311f)continue;
                    auto& bent=data.emplace_back(*a);
                    float fall=.49f*(1-smooth((pit-.27f)/.98f));
                    for(auto &m:bent.part)for(auto& v:m.v){
                        float t=sat((v.p.z-.061f)/.86f);
                        v.p.x+=fall*t;
                        v.p.z-=fall*.65f*t*t;
                        v.n=unit(v.n-X*(fall*v.n.z));
                    }
                    add(&bent,p,tilt,s);
                }else add(a,p,tilt,s);
            }
        }
        center={0,.48f,.85f};span=1.02f;dist=2.86f;tilt=.042f;
        shadowCenter=center;extent=6.2f;
    }
};
