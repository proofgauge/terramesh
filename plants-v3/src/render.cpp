#ifdef LEGACY_PLANT
#include <scene.hpp>
#else
#include "scene.hpp"
#endif
static bool shore=false,smoothBark=false,oliveBark=false;
#include <thread>
#include <chrono>
#include <iostream>
#include <atomic>
using Clock=chrono::steady_clock;
double elapsed(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
constexpr float faraway=1e6;
struct Pixel {V n,col;int mat;};
struct Projected {V p,n,v,c;};
struct Buffer {
    Camera cam;
    vector<float> z;
    vector<Pixel> surface;
    Buffer(Camera c,bool depthOnly):cam(c),z(c.w*c.h,faraway){
        if(!depthOnly)surface.resize(z.size());
    }
    template<bool depth> void render(const Scene& scene,float time){
        auto phase=weights(time);
        fill(z.begin(),z.end(),faraway);
        vector<Projected> pts;
        for(auto& object:scene.objects){
            auto& a=*object.m;
            Wind wind(a,scene.wind*object.force,object.at+scene.offset,scene.direction);
            Rot spin(object.yaw);
            // Deform a shared spray only once per pass, then rotate its instances.
            vector<vector<V>> local(a.part.size());
            for(size_t j=1;j<a.part.size();j++){
                local[j].reserve(a.part[j].v.size());
                for(auto& v:a.part[j].v){
                    V p=v.p*a.scale;
                    local[j].push_back(p+wind.local(p,v.flex*a.scale,j).value(phase));
                }
            }
            for(auto& node:a.nodes){
                Mesh& m=a.part[node.mesh];
                if(m.v.empty())continue;
                V p0=spin(node.base*a.scale);
                V anchor=object.at+(p0+wind.root(p0).value(phase))*object.s;
                float scale=node.scale*a.scale;
                float heading=object.yaw+node.yaw;
#ifndef LEGACY_PLANT
                if(node.mesh && (a.name=="wheat" || a.name=="reed"))heading+=scene.direction;
#endif
                Rot rot(heading);
                float tilt=node.mesh?wind.lean(p0,time):0;
                float ct=cosf(tilt),st=sinf(tilt);
                auto lean=[&](V v){
                    if(!tilt)return v;
                    float d=dot(v,wind.dir);
                    return v+wind.dir*((ct-1)*d+st*v.z)+Z*((ct-1)*v.z-st*d);
                };
                pts.resize(m.v.size());
                int outside=31;
                for(size_t i=0;i<pts.size();i++){
                    Vertex v=m.v[i];
                    V d=v.p*scale;
                    V pos=node.mesh?lean(rot(local[node.mesh][i]*node.scale)):
                        spin(d)+wind.root(spin(d),v.flex*a.scale).value(phase);
                    V world=anchor+pos*object.s;
                    V p=cam.project(world);
                    pts[i].p=p;
                    outside &= (p.x<0)|((p.y<0)<<1)|((p.x>cam.w)<<2)|((p.y>cam.h)<<3)|((p.z<=0)<<4);
                    if(!depth){pts[i].n=lean(rot(v.n));pts[i].c=v.c;pts[i].v=world;}
                }
                if(outside)continue;
                for(auto f:m.f){
                    auto &A=pts[f.a],&B=pts[f.b],&C=pts[f.c];
                    V a=A.p,b=B.p,c=C.p;
                    if(min({a.z,b.z,c.z})<.004f)continue;
                    int x0=max(0,int(ceilf(min({a.x,b.x,c.x})-.5f)));
                    int y0=max(0,int(ceilf(min({a.y,b.y,c.y})-.5f)));
                    int x1=min(cam.w-1,int(floorf(max({a.x,b.x,c.x})-.5f)));
                    int y1=min(cam.h-1,int(floorf(max({a.y,b.y,c.y})-.5f)));
                    if(x0>x1 || y0>y1)continue;
                    V e=b-a,g=c-a;
                    float det=e.x*g.y-e.y*g.x;
                    if(abs(det)<1e-8f)continue;
                    float ux=g.y/det,uy=-g.x/det,vx=-e.y/det,vy=e.x/det;
                    for(int y=y0;y<=y1;y++){
                        float u=ux*(x0+.5f-a.x)+uy*(y+.5f-a.y),v=vx*(x0+.5f-a.x)+vy*(y+.5f-a.y);
                        for(int x=x0;x<=x1;x++,u+=ux,v+=vx){
                            if(u<0||v<0||u+v>1)continue;
                            int i=y*cam.w+x;
                            float h;
                            if(depth)h=a.z+u*e.z+v*g.z;
                            else h=1/((1-u-v)/a.z+u/b.z+v/c.z);
                            if(h>=z[i])continue;
                            z[i]=h;
                            if(!depth){
                                Pixel& px=surface[i];px.mat=f.mat;
                                float bu=u*h/b.z,bv=v*h/c.z;
                                px.n=A.n*(1-bu-bv)+B.n*bu+C.n*bv;
                                px.col=A.c*(1-bu-bv)+B.c*bu+C.c*bv;
                            }
                        }
                    }
                }
            }
        }
    }
    float light(V p,float bias=1.37f)const{
        V q=cam.project(p);
        float u=q.x-.5f,v=q.y-.5f;
        if(u<0||v<0||u>=cam.w-1||v>=cam.h-1)return 1;
        int x=int(u),y=int(v),k=y*cam.w+x;
        u-=x;v-=y;
        float d=q.z-bias/cam.focal;
        float top=mix(float(z[k]>=d),float(z[k+1]>=d),u);
        return mix(top,mix(float(z[k+cam.w]>=d),float(z[k+cam.w+1]>=d),u),v);
    }
};

float noise(float x,float y){
    int i=int(floorf(x)),j=int(floorf(y));float a=smooth(x-i),b=smooth(y-j);
    auto h=[](int i,int j){return float(hash32(unsigned(i)*712393U+unsigned(j)*9137U)>>8)/16777216.f;};
    return mix(mix(h(i,j),h(i+1,j),a),mix(h(i,j+1),h(i+1,j+1),a),b);
}
float terrain(float x,float y){
    return .50f*noise(x,y)+.26f*noise(2.13f*x,2.13f*y)+.15f*noise(4.6f*x,4.6f*y)+.09f*noise(10.5f*x,10.5f*y);
}
struct Lighting {
    V sun,direct,ambient,horizon,zenith,mountain;
    bool moon,dusk;
    Lighting(string light):moon(light=="moon"),dusk(light=="dusk"){
        sun=unit(moon?V{-.232f,1.f,.251f}:dusk?V{-.91f,.43f,.28f}:V{-.72f,-.41f,.86f});
        direct=moon?V{.49f,.76f,1.26f}:dusk?V{2.81f,1.41f,.49f}:V{1.68f,1.53f,1.23f};
        ambient=moon?V{.073f,.134f,.289f}:dusk?V{.37f,.33f,.39f}:V{.48f,.55f,.66f};
        horizon=moon?V{.066f,.144f,.323f}:dusk?V{1.6,.64,.265}:V{1.32,1.36,1.36};
        zenith=moon?V{.003,.014,.054}:dusk?V{.13,.19,.39}:V{.075,.27,.59};
        mountain=moon?V{.025,.058,.133}:dusk?V{.32,.213,.18}:V{.29,.411,.49};
    }
    V sky(V d)const{
        float a=atan2f(d.x,d.y),h=d.z;
        V base=mix(horizon,zenith,1-expf(-3.89f*max(0.f,h)));
        float c=terrain(a*4,h*19+11);
        base=mix(base,horizon,smooth((c-.52f)*4.2f)*.64f);
        float glare=sat(dot(sun,d));
        if(moon)base+=direct*(.062f*powf(glare,38)+.14f*powf(glare,460));
        else base+=direct*(.44f*powf(glare,11)+1.3f*powf(glare,147));
        if(moon && h>.118f){
            float distance=len(d-sun);
            if(distance<.013f){
                float face=terrain(a*190,h*184);
                base=V{1.6f,1.7f,1.88f}*(.7f+.53f*face);
            }
            float grain=noise(950*a,h*950);
            base+=V{.69f,.73f,.78f}*smooth((grain-.961f)*26);
        }
        for(int j=0;j<3;j++){
            float line=.194f-.045f*j-.126f*terrain(a*4,23.74f*j)+.014f*terrain(a*38,7*j);
            if(h<line)base=mix(mountain,horizon,.14f*(2-j)+.16f*terrain(a*21,h*9));
        }
        return base;
    }
};
struct Studio {
    Scene& scene;
    Buffer view,shadow;
    vector<Buffer> ao;
    Lighting l;
    bool silk;
    float span;
    Studio(Scene& s,Camera cam,Lighting l,int shadowRes,bool silhouette):
        scene(s),view(cam,false),shadow(Camera(s.shadowCenter+l.sun*90,s.shadowCenter,s.extent,shadowRes,shadowRes,true),true),
        l(l),silk(silhouette),span(s.span){
        if(silk)return;
        for(int j=0;j<3;j++){
            V axis=unit(ray(golden*j+1.21f)+Z*(j==0?3.8f:.74f));
            int side=min(shadowRes/2,1280);
            ao.emplace_back(Camera(s.shadowCenter+axis*90,s.shadowCenter,s.extent,side,side,true),true);
        }
        vector<thread> runners;
        for(auto& a:ao)runners.emplace_back([&a,&s]{a.render<true>(s,0);});
        for(auto& runner:runners)runner.join();
    }
    V shade(int x,int y)const{
        auto& cam=view.cam;
        V d=cam.view(x+.5f,y+.5f);
        int i=y*cam.w+x;
        float z=view.z[i];
        bool ground=(z==faraway);
        if(silk)return ground?V{1,1,1}:V{.005,.005,.005};
        if(d.z<0 && -cam.eye.z/d.z<z){
            z=-cam.eye.z/d.z;ground=true;
        }
        if(ground && !scene.field && (d.z>=0 || z>cam.focal*span/cam.h*3.2f)){
            return V{.91f,.865f,.74f}*(1-.22f*y/cam.h);
        }
        if(ground && scene.field && (d.z>=0 || z>65))return l.sky(unit(d));
        V p=cam.eye+d*z;
        float bias=ground?2.f:min(10.0f,.98f+1.47f/(abs(dot(view.surface[i].n,l.sun))+.05f));
        float light=shadow.light(p,bias);
        float ambient=(ao[0].light(p,2.4)+ao[1].light(p,2.4)+ao[2].light(p,2.4))/3;
        if(ground){
            if(!scene.field){
                V c=V{.91f,.865f,.74f}*(1-.22f*y/cam.h);
                V shadowTint={.46,.49,.55};
                float strength=(1-.39f*(1-ambient));
                return c*mix(shadowTint,V{1,1,1},light)*strength;
            }
            float v=terrain(p.x*1.1,p.y*1.1),detail=terrain(p.x*18,p.y*18);
            if(shore && p.x<.19f+.164f*sinf(3.1f*p.y)+.095f*(v-.5f)){
                float limit=sat(1.f-abs(p.y)/9.f);
                float r=limit*(sinf(46*p.y+.29f*sinf(43*p.x)+7*v)+.36f*cosf(73*p.y+15*p.x+9*detail));
                V n=unit(V{.049f*(detail-.5f),.063f*r,1});
                V refl=unit(d-n*(2*dot(d,n)));
                float f=.056f+.48f*powf(1-sat(-unit(d).z),4);
                V c=mix(rgb(0x386659),rgb(0x9c9566),(.57f*v+.31f*detail))*(.52f+.52f*light);
                return mix(c,l.sky(refl),f)+l.direct*(light*.24f*powf(sat(dot(refl,l.sun)),181));
            }
            V soil=mix(rgb(0xa07148),rgb(0xe5c68f),v);
            soil=mix(soil,rgb(0x877831),smooth((v-.44f)*7));
            V c=soil*(.5f+detail)*(l.direct*(light*l.sun.z)+l.ambient*(.38f+.44f*ambient));
            return mix(c,l.mountain,smooth((z-12)/46.f));
        }
        auto px=view.surface[i];
        V n=unit(px.n),eye=-unit(d),albedo=px.col;
        bool back=dot(n,eye)<0;
        if(back)n=-n;
        bool leaf=px.mat==LEAF||px.mat==OLIVE||px.mat==SCALE||px.mat==DRY||px.mat==PETAL;
        if(smoothBark && px.mat==LEAF && back)albedo=albedo*V{1.13f,1.15f,1.43f}+V{.062f,.073f,.052f};
        if(px.mat==OLIVE && back)albedo=albedo*V{1.19,1.13,1.22}+V{.167,.189,.21};
        if(px.mat==BARK && smoothBark){
            float pore=noise(p.x*201+p.y*163,p.z*341);
            float tint=terrain(.86f*p.x+p.y*3,p.z*4);
            albedo=albedo*(.863f+.233f*tint+.071f*pore);
            n=unit(n+V{tint-.5f,pore-.5f,0}*.072f);
        }else if(px.mat==BARK && oliveBark){
            float x=abs(n.y)>abs(n.x)?p.x:p.y;
            float h=p.z*6.f+noise(x*9,p.z*2.3f)*.35f;
            float a=x*42+noise(x*18,h)*.55f;
            float grain=noise(a*3,h*2.6f),fine=noise(a*8.9f,p.z*122.f);
            float crack=smooth((.27f-noise(a,h))/.16f);
            // Broken vertical seams with staggered transverse edges, in metres.
            float t=x*17.6f+.126f*noise(21*x,h*1.2f)+.081f*noise(x*120,73*p.z);
            float j=floorf(t),k=.136f+.105f*noise(j,3.41f);
            float s=p.z/k+noise(j,13.5f)+.136f*sinf(t*4)+.057f*grain;
            float split=smooth(1-abs(t-roundf(t))/.064f);
            float groove=smooth(1-abs(s-roundf(s))/.034f);
            float border=max(split,groove);
            albedo=albedo*((1-.638f*border)*(.919f+.265f*noise(j,floorf(s))));
            n=unit(n+V{.371f*split,0,-.274f*groove});
            float lichen=smooth((terrain(p.x*6+p.y*6,7*p.z)-.625f)*11.f);
            albedo=mix(albedo,rgb(0xb1b098),lichen*.39f);
            albedo=albedo*((.59f+.5f*grain+.36f*fine)*(1-.62f*crack)*(.52f+.48f*sat(p.z*3)));
            n=unit(n+V{grain-.5f,fine-.5f,.083f*crack}*.37f);
        }else if(px.mat==BARK){
            V p1=p*31;
            float a=p1.x+.48f*sinf(1.94f*p.z)+.32f*p1.y+.56f*noise(p1.x,p1.z*.32f);
            float b=p1.z*.25f+6.4f*p.y;
            float grain=terrain(a,b),fissure=noise(a*5.1f,b*2);
            float patina=terrain(p1.y*.16f,p1.z*.29f+p1.x*.15f);
            albedo=mix(albedo,albedo*V{1.13f,1.41f,1.09f},smooth((patina-.54f)*6));
            albedo=albedo*((.42f+grain)*(.63f+.72f*fissure)*(.58f+.42f*sat(p.z*4)));
            n=unit(n+V{grain-.5f,fissure-.5f,0}*.43f);
        }
        if(leaf && span<1.6f){
            float mottling=noise(746*p.x+327*p.z,671*p.y+97*p.x);
            albedo=albedo*(.95f+.1f*mottling);
        }
        float ndl=dot(n,l.sun),up=.58f+.34f*n.z;
        float lambert=leaf?.19f+.8f*max(0.f,ndl):max(0.f,ndl);
        V trans{};
        if(leaf && ndl<0)trans=V{.78f,.79f,.37f}*(-ndl)*(.74f+.48f*sat(dot(l.sun,-eye)));
        V sky=l.ambient*(up*(.39f+.61f*ambient));
        V bounce=V{.95f,.73f,.45f}*l.ambient*((1-up)*(.14f+.38f*ambient));
        V total=albedo*(sky+bounce+l.direct*light*(V{lambert,lambert,lambert}+trans));
        float shine=powf(sat(dot(n,unit(eye+l.sun))),leaf?24:16);
        total+=l.direct*(shine*(leaf?.093f:px.mat==FRUIT?.14f:.029f)*light);
        if(scene.field)total=mix(total,l.mountain,sat((z-2)*.014f)*.84f);
        return total;
    }
    void draw(float time,int ss,vector<uint8_t>& bytes){
        thread shad([&]{if(!silk)shadow.render<true>(scene,time);});
        view.render<false>(scene,time);shad.join();
        int w=view.cam.w/ss,h=view.cam.h/ss;
        if(getenv("MEASURE_REVERSE")){
            int f=0,b=0,silver=0;
            for(int y=0;y<view.cam.h;y++)for(int x=0;x<view.cam.w;x++){
                int j=x+y*view.cam.w;
                if(view.z[j]==faraway || view.surface[j].mat!=OLIVE)continue;
                if(dot(view.surface[j].n,view.cam.view(x+.5f,y+.5f))>0){
                    ++b;
                    V c=shade(x,y);
                    float lum=.2126f*c.x+.7152f*c.y+.0722f*c.z;
                    if(lum*(1+.29f*lum)/(.92f+lum)>.346f)++silver;
                }else ++f;
            }
            cerr<<"Laminal "<<f<<" "<<b<<" "<<100.f*b/max(1,b+f)<<"% silver "<<100.f*silver/max(1,b+f)<<"%"<<endl;
        }
        bytes.resize(w*h*3);
        atomic<int> row(0);
        auto pass=[&](){
            while(true){
                int y=row++;if(y>=h)return;
                for(int x=0;x<w;x++){
                    V c;
                    for(int j=0;j<ss;j++)for(int i=0;i<ss;i++)
                        c+=shade(x*ss+i,y*ss+j);
                    c=c/(ss*ss);
                    int idx=(y*w+x)*3;
                    auto encode=[&](float v){
                        if(!silk)v=v*(1+.29f*v)/(.92f+v);
                        return uint8_t(sqrtf(sat(v))*255+.5f);
                    };
                    bytes[idx]=encode(c.x);bytes[idx+1]=encode(c.y);bytes[idx+2]=encode(c.z);
                }
            }
        };
        thread a(pass),b(pass),c(pass);pass();a.join();b.join();c.join();
    }
};

int main(int argc,char** argv){
    if(argc!=27){cerr<<"Use render.py\n";return 1;}
    auto start=Clock::now();
    string id=argv[1],season=argv[4],mode=argv[11],light=argv[12];
    float age=stof(argv[2]),h=stof(argv[3]),wind=stof(argv[7]);
    unsigned seed=stoul(argv[5]);
    int lod=stoi(argv[6]),w=stoi(argv[13]),height=stoi(argv[14]),ss=stoi(argv[15]),atlas=stoi(argv[16]);
    int frames=stoi(argv[17]);float time=stof(argv[18]);
    shore=mode=="bank";
#ifndef LEGACY_PLANT
    smoothBark=id=="fig";oliveBark=id=="olive";
#endif
    Scene s(wind,{stof(argv[8]),stof(argv[9]),0},stof(argv[10]));
    if(mode=="grove")s.orchard(seed,lod);
    else if(mode=="wave")s.wheatfield(seed);
    else {
        Model *a=s.plant(id,age,h,season,seed,lod);
        s.add(a);
        float width=0;
        for(auto node:a->nodes){
            Rot spin(node.yaw);
            for(auto& v:a->part[node.mesh].v){
                V p=node.base+spin(v.p)*node.scale;
                width=max(width,abs(dot(p,ray(s.azimuth)))*a->scale);
            }
        }
        float ratio=float(w)/height;
        s.span=max(h*1.26f,width*2.43f/ratio);
        s.center=Z*(h*.489f);
        if(mode=="plate"){
            float edge=width+.39f;
            s.person(ray(s.azimuth)*edge+ray(s.azimuth+pi/2)*.08f);
            s.span=max({s.span,2.17f,(width+edge+.54f)*1.16f/ratio});
            s.center=Z*(max(h,1.7f)*.485f)+ray(s.azimuth)*.205f;
        }
        s.dist=s.span*3.31f;s.tilt=.078f;
        s.shadowCenter=s.center;s.extent=s.span*max(1.55f,ratio*1.17f);
        if(mode=="landscape"){
            s.field=true;s.dist=s.span*1.86f;s.tilt=-.033f;
            s.understory(3600,V{},V{.84f*s.span,1.1f*s.span,0},seed+18,false);
        }
        if(mode=="bank" || mode=="detail" || mode=="branch" || mode=="cutting"){
            if(mode=="cutting"){
                a->nodes.clear();
                a->place(1+int(a->part.size())/2,Z*(2/a->scale),0);
            }
            s.center=V{stof(argv[19]),stof(argv[20]),stof(argv[21])};
            if(mode=="cutting")s.center.z+=2;
            s.span=stof(argv[22]);s.dist=stof(argv[23]);s.azimuth=stof(argv[24]);s.tilt=stof(argv[25]);
            s.shadowCenter=s.center;s.extent=s.span*ratio*1.6;
            s.field=(shore||mode=="branch");
        }
    }

    Camera cam=s.camera(w*ss,height*ss);
    Studio studio(s,cam,Lighting(light),atlas,mode=="silhouette");
    cerr<<id<<"  span "<<s.span<<"  setup "<<elapsed(start)<<"s\n";
    vector<uint8_t> bytes;
    float step=stof(argv[26]);
    for(int f=0;f<frames;f++){
        studio.draw(time+f*step,ss,bytes);
        if(fwrite(bytes.data(),1,bytes.size(),stdout)!=bytes.size())return 1;
        if(f==0||f%24==23)cerr<<id<<"  frame "<<f+1<<"  total "<<elapsed(start)<<"s\n";
    }
    return 0;
}
