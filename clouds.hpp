#pragma once
#include "air.hpp"

struct Layer { V radiance; float clear; };
struct Weather {
    Field field;
    int kind;                 // 0 mixed, 1 cirrus, 2 cumulus, 3 stratus, 4 squall
    float amount,t,wind;
    // Coordinates in cloud height units. The path across the sky approaches
    // a finite distance at the horizon because of the curvature of the Earth.
    float edge(V v) const {return 1.f/sqrtf(.008f+sq(v.y));}
    V drift() const {return V{.87f,0,-.49f}*(wind*t*.001f);}
    float puffs(V p,int fine,float cutoff)const{
        V q{p.x*1.02f,p.y*1.78f,p.z*1.02f};
        float total=.78f*field.n(q)+.36f*field.n(q*2.21f+V{1.95f,.011f*t,2.03f});
        if(fine>0 && total>cutoff-.49f){
            q=q*4.77f+V{4,.009f*t,-3};
            total+=.23f*field.n(q);
            if(fine>1 && total>cutoff-.255f){
                q=q*2.17f+V{.008f*t,9,0};
                total+=.132f*field.n(q)+.076f*field.n(q*2.03f)+.043f*field.n(q*4.29f);
            }
        }
        return total;
    }
    float cloud(V p,int fine)const{
        float a=(p.y-1.f)*1.43f;
        if(a<0 || a>1)return 0;
        float low=kind==4?.25f:.168f;
        float q=.64f-.775f*amount+.55f*sq((a-.31f)*1.52f);
        if(kind==4)q-=.25f;
        return sat(3.12f*(puffs(p-V{0,1,0},fine,q)-q))*ramp(0,low,a)*ramp(1,.68f,a);
    }
    float wisps(V p)const{
        float x=p.x*.92f+p.z*.46f,y=p.z*.92f-p.x*.46f;
        float body=field.fb(x*.67f,y*.81f,4);
        float u=y*4.8f+.40f*field.fb(x,y,3)+.44f*sinf(1.51f*x+.023f*t);
        float comb=field.fb(x*1.04f+.021f*t,u*1.27f,5,.57f);
        return sat((body+comb*.41f-.63f+amount*.87f)*.84f);
    }
    float slab(V p)const{
        return sat(.07f+.85f*amount+.36f*field.fb(p.x*1.4f,p.z*1.4f,7)
                -.28f*fabsf(field.fb(p.x*4.4f,p.z*4.4f,5)));
    }
    Layer trace(V v,V bg,V light,V lit,V soft,int count)const{
        if(amount<.0001f||v.y<.001f)return {bg,1};
        float z=edge(v);
        float fade=ramp(.021f,.246f,v.y)*ramp(0,.12f,amount);
        V pos=v*z-drift();
        V colour=bg;
        float clear=1;
        float fw=sat(light.dot(v));
        if(kind==1||kind==0){
            float veil=wisps(pos*1.26f+drift()*.89f)*(.57f+.38f*amount);
            if(kind==0)veil*=.16f;
            float alpha=veil*fade;
            colour=mix(colour,soft+lit*(.84f+1.1f*powf(fw,7)),alpha);
            clear=1-alpha;
        }
        if(kind==3){
            float d=slab(pos);
            float a=ramp(.036f,.65f,d)*fade;
            V gray=soft*(.88f-.48f*d)+lit*(.39f-.25f*d+.55f*powf(fw,19)*(1-d));
            colour=mix(colour,gray,a);
            clear=1-a;
        }
        if(kind==0||kind==2||kind==4){
            // Constant spacing in distance, not height. Samples near the
            // horizon would otherwise lie on thin, visible horizontal bands.
            float trans=1,ds=.66f/count;
            float distance=sqrtf(1+z*z*(1-v.y*v.y));
            V sum{};
            float weight=(kind==4?12.f:13.5f)*ds;
            V adv=drift();
            V layer{v.x*z,1,v.z*z};
            V ray=layer*(ds/distance);
            // Trace from below. The sunward optical depth resolves the
            // lit rims and the shadowed face of each rising turret.
            float near=distance/ds;
            for(int i=int(near);i<=int(near*1.7f);i++){
                V p=ray*(i+.5f)-adv;
                float d=cloud(p,2);
                if(d<.0002f)continue;
                float sh=cloud(p+light*.058f,1)*.27f+cloud(p+light*.155f,1)*.36f+
                         cloud(p+light*.295f,0)*.45f+cloud(p+light*.52f,0)*.4f;
                float sun=expf(-sh*4.75f);
                float rise=sat((p.y-1)*1.64f);
                float a=1-expf(-weight*d);
                float silver=.24f+.86f*powf(fw,7)+2.8f*powf(fw,50);
                V scatter=lit*(.050f+sun*(silver+.76f)*(.62f+.57f*rise))+
                          soft*(.32f+.50f*rise+.18f*sun);
                if(kind==4)scatter=scatter*V{.37f,.39f,.44f};
                sum=sum+scatter*(trans*a);
                trans*=1-a;
                if(trans<.0001f)break;
            }
            colour=mix(colour,sum+colour*trans,fade);
            clear*=1-(1-trans)*fade;
            if(kind==4){
                float x=7.f*(v.x+.7f*v.z);
                float front=field.fb(1.6f*v.x,1.6f*v.z,4);
                float cell=ramp(-.46f,.21f,front);
                float streak=field.fb(x*12+v.y*12+t*.04f,v.y*2,6,.62f);
                float curtain=sat(.23f+cell*(.60f+.19f*streak));
                float rain=ramp(.51f+.17f*front,.14f,v.y)*curtain*ramp(.0f,.28f,amount);
                colour=mix(colour,soft*V{.18f,.19f,.24f}+lit*.032f,rain);
                clear*=1-rain;
            }
        }
        // Air separating the cloud layer from the observer.
        return {mix(colour,bg,.62f*expf(-v.y*13.f)),clear};
    }
};
