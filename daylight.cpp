#include "clouds.hpp"
struct Sky {
    Air air;
    Source sun,moon;
    Weather wx;
    V ambient,cloudSun,cloudShade,night,light;
    float attenuation;
    explicit Sky(const double *c):air(c[10]),wx{{uint32_t(c[11])*73471u+13579u},int(c[12]),float(c[13]),float(c[14]),float(c[15])}{
        // x east, y zenith, z north. Irradiance and radiance in photometric units.
        V s{float(c[0]),float(c[1]),float(c[2])},m{float(c[3]),float(c[4]),float(c[5])};
        sun.init(air,s,c[6],c[8],V{1.035f,1,.972f});
        moon.init(air,m,c[7],c[9],V{1.02f,1,.92f});
        attenuation=c[16];
        light=mix(m,s,ramp(-12,-7,sun.angle));
        night=V{.00014f,.00021f,.00040f};
        float a=s.y;
        V fill{};
        for(int i=0;i<32;i++){
            float x=(i+.5f)/32,az=2.39996f*i;
            V v=V{sqrtf(1-x*x)*sinf(az),x,sqrtf(1-x*x)*cosf(az)};
            fill=fill+clearAir(v)*(x/16);
        }
        ambient=fill;
        V cloudTop=air.beam(2,s.y)*sun.top;
        V glow=V{1,.38f,.12f}*(ramp(-9,-1,sun.angle)*ramp(9,-1,sun.angle)*.84f*fill.Y());
        cloudSun=(cloudTop*(.148f*sat(.3f+1.1f*a))+air.beam(2,m.y)*moon.top*.092f)*attenuation+glow;
        cloudShade=(fill*.98f+white*(.46f*fill.Y())+cloudSun*.14f)*V{.79f,.90f,1.04f};
    }
    V clearAir(V v) const{
        return (sun.sample(v)*attenuation+moon.sample(v)+night*(1+.47f*expf(-v.y*7)));
    }
    Layer evaluate(V v,int samples)const{
        if(v.y<0){
            V down=ambient+(sun.beam*(attenuation*max(0.f,sun.dir.y))+moon.beam*max(0.f,moon.dir.y))*.16f;
            return {down*V{.17f,.135f,.105f}*(1-.38f*wx.amount),0};
        }
        return wx.trace(v,clearAir(v),light,cloudSun,cloudShade,samples);
    }
    V disc(V v,float radius)const{
        V add{};
        if(v.y<0)return {};
        V q=v-sun.dir;
        float sep=sqrtf(q.dot(q));
        float m=max(.000001f,radius*.56f);
        if(sep<sun.size+m){
            float f=ramp(sun.size+m,sun.size-m,sep);
            add=sun.beam*(attenuation*f/(pi*sq(sun.size)));
        }
        q=v-moon.dir;sep=sqrtf(q.dot(q));
        if(sep<moon.size+m){
            V n=q/moon.size-moon.dir*sqrtf(max(0.f,1-sq(sep/moon.size)));
            float face=sat(n.dot(sun.dir)*7+.23f);
            float fraction=.5f*(1-sun.dir.dot(moon.dir));
            float f=ramp(moon.size+m,moon.size-m,sep);
            float detail=1+.14f*wx.field.fb(n.x*4+n.z,n.y*5+n.z,4);
            add=add+moon.beam*(detail*face*f/(pi*sq(moon.size)*max(.025f,fraction)));
        }
        return add;
    }
};
#include "hills.hpp"
extern "C" {
Sky *make_sky(const double* config){return new Sky(config);}
void destroy_sky(Sky* s){delete s;}
void fetch_lights(const Sky* s,float* out){
    int k=0;
    for(const Source* a:{&s->sun,&s->moon}){
        float clear=s->evaluate(a->dir,64).clear;
        V x=a->beam*(clear*(a==&s->sun?s->attenuation:1));
        out[k++]=x.x;out[k++]=x.y;out[k++]=x.z;out[k++]=clear;
    }
    out[k++]=s->ambient.x;out[k++]=s->ambient.y;out[k]=s->ambient.z;
}
void frame(const Sky* s,int w,int h,float heading,float elevation,float fov,int samples,int disks,int terrain,
           V *out,float *through){
    float a=heading*rad,e=elevation*rad;
    V forward{cosf(e)*sinf(a),sinf(e),cosf(e)*cosf(a)},right{cosf(a),0,-sinf(a)};
    V up=forward.cross(right);
    float step=2*tanf(.5f*fov*rad)/w;
    #pragma omp parallel for schedule(dynamic,4)
    for(int y=0;y<h;y++){
        float lat=pi*(.5f-(y+.5f)/h);
        V mid=forward+up*((h*.5f-y-.5f)*step);
        for(int x=0;x<w;x++){
            V v;
            if(fov>0)v=(mid+right*((x+.5f-w*.5f)*step)).norm();
            else{
                float lon=2*pi*((x+.5f)/w-.5f);
                v={sinf(lon)*cosf(lat),sinf(lat),cosf(lon)*cosf(lat)};
            }
            if(terrain && landscape(*s,v,out[y*w+x])){
                through[y*w+x]=0;
                continue;
            }
            Layer p=s->evaluate(v,samples);
            V value=p.radiance;
            if(disks)value=value+s->disc(v,step)*p.clear;
            out[y*w+x]=value;
            through[y*w+x]=p.clear;
        }
    }
}
}
#include "room.hpp"
