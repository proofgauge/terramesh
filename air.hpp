#pragma once
#include "noise.hpp"
// Kilometres. Single scattering on a spherical planet with three extinction
// profiles. The broad diffuse component represents unresolved higher orders.
struct Air {
    static constexpr float R=6371,top=92;
    static constexpr int NH=160,NC=300,NE=88,NA=144;
    vector<V> tr,from;
    V betaR{.00545f,.0127f,.0301f},betaA,ozone{.00074f,.00194f,.00010f};
    float dust;
    explicit Air(float d):tr((NH+1)*(NC+1)),dust(d){
        betaA=mix(V{.010f,.016f,.027f},V{.318f,.339f,.354f},d*d);
        #pragma omp parallel for
        for(int i=0;i<=NH;i++){
            float h=top*sq(float(i)/NH);
            for(int j=0;j<=NC;j++){
                float a=1.22f*sq(float(j)/NC)-.22f;
                float horizon=-sqrtf(h*(2*R+h))/(R+h);
                tr[i*(NC+1)+j]=integrate(h,max(a,horizon))*ramp(-.0046f,.0046f,a-horizon);
            }
        }
    }
    static float path(float h,float mu){
        float m=(R+h)*mu;
        return sqrtf(sq(m)+(top-h)*(2*R+h+top))-m;
    }
    static float altitude(float h,float mu,float s){
        float q=s*(2*(R+h)*mu+s);
        return max(0.f,h+q/(sqrtf(sq(R+h)+q)+R+h));
    }
    static V gas(float h){
        return {expf(-h*.125f),expf(-h/1.42f),expf(-.5f*sq((h-24)/8.5f))};
    }
    V scatter(V p)const{return betaR*p.x+betaA*p.y+ozone*p.z;}
    V integrate(float h,float mu)const{
        float end=path(h,mu),prev=0;
        V sum{};
        for(int j=1;j<=64;j++){
            float next=end*sq(j/64.f);
            sum=sum+gas(altitude(h,mu,.5f*(next+prev)))*(next-prev);
            prev=next;
        }
        return extinction(scatter(sum));
    }
    V beam(float h,float c)const{
        float a=sqrtf(sat(h/top))*NH,b=sqrtf(sat((c+.22f)/1.22f))*NC;
        int i=min(NH-1,int(a)),j=min(NC-1,int(b));
        auto p=&tr[i*(NC+1)+j];
        return mix(mix(p[0],p[1],b-j),mix(p[NC+1],p[NC+2],b-j),a-i);
    }
    // Phase functions integrate to one over the sphere.
    V line(V view,V sun)const{
        float mu=view.y,g=.76f-.06f*dust,cs=view.dot(sun);
        float ray=3*(1+cs*cs)/(16*pi),k=1+g*g-2*g*cs;
        float aerosol=(1-g*g)/(4*pi*k*sqrtf(k));
        float end=path(0,mu),s=0;
        V incoming{},tau{};
        for(int i=1;i<=44;i++){
            float next=end*sq(i/44.f),step=next-s,x=s+.5f*step;
            float h=altitude(0,mu,x),a=(R*sun.y+x*cs)/(R+h);
            V density=gas(h)*step,dt=scatter(density);
            V event=betaR*(density.x*ray)+betaA*(density.y*.918f*aerosol);
            incoming=incoming+event*beam(h,a)*extinction(tau+dt*.5f);
            tau=tau+dt;
            s=next;
        }
        return incoming;
    }
};
struct Source {
    V dir,top,beam;
    float size,angle,normal;
    vector<V> sky;
    static float indirect(float elevation) {
        constexpr float e[]={-20,-18,-15,-12,-9,-6,-4,-2,0,3,6,12,25,45,68,90};
        constexpr float l[]={0.000001f,.000035f,.00055f,.007f,.11f,1.24f,6,32,145,460,870,1530,2550,3600,4200,4500};
        int i=1;
        while(i<15 && e[i]<elevation)i++;
        return l[i-1]*powf(l[i]/l[i-1],sat((elevation-e[i-1])/(e[i]-e[i-1])));
    }
    void init(const Air &air,V light,float diameter,float illuminance,V tint) {
        dir=light; size=diameter*rad*.5f;
        top=tint*(illuminance/tint.Y());
        beam=air.beam(0,light.y)*top*ramp(-.25f,.25f,light.y/rad);
        normal=illuminance; angle=asinf(clamp(dir.y,-1.f,1.f))/rad;
        constexpr int NE=Air::NE,NA=Air::NA;
        sky.assign((NE+1)*(NA+1),V{});
        if(angle<-20 || illuminance<1.e-9f)return;
        V sun{0,light.y,sqrtf(max(0.f,1-light.y*light.y))};
        float high=indirect(angle)*illuminance/126000.f;
        #pragma omp parallel for
        for(int i=0;i<=NE;i++){
            float el=sq(float(i)/NE)*pi*.5f,y=sinf(el),h=cosf(el);
            for(int j=0;j<=NA;j++){
                float az=pi*j/NA;
                V v{h*sinf(az),y,h*cosf(az)};
                V single=air.line(v,sun)*top;
                float dusk=ramp(9,-2,angle);
                V ambient=mix(V{.36f,.70f,1.35f},V{.101f,.35f,1.11f},dusk);
                ambient=mix(ambient,V{.32f,.39f,.76f},air.dust*.47f);
                float band=expf(-el*4.f);
                V halo=V{1.6f,.44f,.17f}*(band*dusk*powf(.5f+.5f*cosf(az),2.8f));
                // Longer tangent paths through the ozone layer during twilight.
                float blue=ramp(1,-6,angle)*ramp(.05f,.53f,y);
                single=single*mix(white,V{.28f,.93f,1.10f},blue);
                V other=(ambient*(1.02f-.37f*y)+halo*1.5f)*(high*(1+.5f*air.dust)/pi);
                // A dense dust column redistributes light into a broad,
                // nearly neutral source. This term vanishes in clean air.
                float dustHalo=ramp(.38f,.96f,air.dust);
                other=other+V{1.04f,1.f,.927f}*(dustHalo*high*(1.65f-.58f*y));
                sky[i*(NA+1)+j]=single+other;
            }
        }
    }
    V sample(V v)const{
        if(angle<-20)return {};
        constexpr int NE=Air::NE,NA=Air::NA;
        float y=max(0.f,v.y);
        float den=sqrtf(max(1.e-12f,(1-y*y)*(1-dir.y*dir.y)));
        float u=sqrtf(2*asinf(min(1.f,y))/pi)*NE;
        float a=acosf(clamp((v.x*dir.x+v.z*dir.z)/den,-1.f,1.f))*NA/pi;
        int i=min(NE-1,int(u)),j=min(NA-1,int(a));
        auto q=&sky[(NA+1)*i+j];
        return mix(mix(q[0],q[1],a-j),mix(q[NA+1],q[NA+2],a-j),u-i);
    }
};
