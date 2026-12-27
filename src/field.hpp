#pragma once
#include "shape.hpp"
enum Kind {River,Sea,Lake,Vessel,Rain,Wade};
struct Request{
    int kind,style,seed,dusk,close;
    float width,speed,silt,wind,sky,shake;
};
struct Box {float x,y,dx,dy;};
struct State{float z=0,u=0,v=0,foam=0;};
struct Wave{float x,y,amp,omega,phase;};
struct Field{
    Request r;
    vector<Wave> waves;
    float radius,offset;
    Field(Request req):r(req){
        radius=r.style==0?.186f:r.style==1?.083f:.049f;
        offset=r.seed*.6723f;
        RNG g{unsigned(r.seed+137)};
        float scale=r.kind==Sea?1.8f:r.kind==Lake?.84f:r.kind==Rain?.064f:r.kind==Vessel?radius*.22f:.39f;
        for(int i=0;i<19;i++){
            float wavelength=scale*powf(.817f,i)*g(.89f,1.14f);
            float k=tau/wavelength;
            float dir=r.kind==Sea?-1.93f+g(-.59f,.59f):g(-1.41,1.41);
            float slope=(r.kind==Sea?.035f:r.kind==Lake?.0067f:.017f)*g(.6,1.17)*(.27f+.33f*r.wind);
            float w=sqrtf(9.81f*k+.000072f*k*k*k);
            if(r.kind==Vessel)slope=.0023f*r.shake;
            waves.push_back({cosf(dir)*k,sinf(dir)*k,slope/k,w,g.angle()});
        }
    }
    float bank(float x,int sign)const{
        float j=offset+6.8f*sign;
        return .5f*r.width*sign+min(r.width/18.f,1.f)*
          (1.16f*sinf(x*.257f+j)+1.48f*(fb(.38f*x,j)-.5f)+.493f*(fb(x*2.4f,j)-.5f));
    }
    float crossShore(float x,float y)const{
        return y+1.62f+.36f*x+.281f*sinf(.88f*x+offset)+.327f*(fb(x*.56f,offset)-.5f)
               +.185f*(fb(x*4.f,offset)-.5f);
    }
    float bed(float x,float y)const{
        if(r.kind==River||r.kind==Wade){
            float d=max(bank(x,-1)-y,y-bank(x,1));
            float low=.12f*d+.043f*(fb(3.7f*x,3.7f*y)-.5f);
            float rim=.81f*smooth((d-.33f+.74f*(fb(.9f*x,.9f*y)-.5f))/.67f);
            float cut=(.46f*fb(x*.65f,2*y)+.42f*fb(x*2.5f,4*y)-.39f)*smooth(d*2);
            return max(-1.91f,low+rim+cut)+.023f*(noise(17*x,17*y)-.5f);
        }
        if(r.kind==Sea)return -.119f*crossShore(x,y)+.026f*(fb(.69f*x,.82f*y)-.5f)+.014f*(fb(x*6,y*6)-.5f);
        if(r.kind==Lake)return -.245f*(y+3.77f)+.13f*(fb(x,y)-.5f);
        if(r.kind==Rain){
            float j=floorf(y/.58f),u=x/.883f+j*.478f,v=y/.58f;
            float joint=min(.883f*abs(fract(u+.005f*noise(x*17,y*9))-.5f),.58f*abs(fract(v+.005f*noise(x*12,17*y))-.5f));
            return .048f*(fb(x*.628f+9,y*.743f+7)-.515f)+.0068f*(fb(5*x,6*y)-.5f)-.009f*expf(-joint*138.f);
        }
        return -radius*.63f;
    }
    float surge(float x,float y,float t)const{
        return (crossShore(x,y)+.129f*sinf(x*2.5f+t*.86f)+.076f*sinf(4.23f*x+3*y-.9f*t))*1.773f+2.018f*t+offset*.31f;
    }
    float rise(float t)const{return smooth((t-.42f)/1.65f);}
    State eval(float x,float y,float t)const{
        State f;
        float xx=x,yy=y;
        if(r.kind==River||r.kind==Wade){
            float edge=min(y-bank(x,-1),bank(x,1)-y);
            float U=r.speed*(.27f+.73f*smooth(edge/2.45f))*(.9f+.21f*noise(x*.31f,y*.51f));
            f.u=U; f.v=U*.214f*sinf(.39f*x+.72f*y+.46f*t);
            for(int i=0;i<4;i++){
                float dx=x-(-2.9f+i*3.54f),dy=y-(r.kind==Wade?.52f*(i-1.6f):(-r.width*.36f+1.29f*i));
                if(r.kind==River&&i==1){dx=x-2.07f;dy=y-bank(2.07f,-1)-3.72f;}
                float a=(i%2?-.84f:.95f)*r.speed*expf(-.81f*(dx*dx+dy*dy));
                f.u+=a*dy; f.v-=a*dx;
                f.z-=.029f*abs(a)*expf(-10*(dx*dx+dy*dy));
                float spin=1.31f*a*t;
                xx+=dx*(cosf(spin)-1)+dy*sinf(spin);
                yy+=dy*(cosf(spin)-1)-dx*sinf(spin);
            }
            xx-=U*t;
            yy-=.103f*sinf(1.13f*xx+.83f*y+t*.59f);
            f.z+=.032f*(fb(xx*.93f,yy*2.94f)-.5f)+.004f*sinf(6*yy+2*xx+.92f*noise(xx*.67f,3*y));
            f.foam=.32f*smooth(9*(fb(3.2f*xx,11*yy)-.74f));
            if(r.kind==Wade){
                float d=dist(x*1.04f,y*1.32f),q=max(0.f,d-.16f);
                float a=smooth((t-.054f)*2);
                f.z+=.017f*cosf(q*26-t*8.61f)*expf(-q*2.58f)*(1+.63f*a);
                f.z+=.025f*expf(-sq((q-(t-.41f)*.59f)/.137f));
                float wake=abs(y)-.25f-.29f*x;
                if(x>0){
                    float gain=expf(-3.6f*abs(wake)-.72f*x);
                    f.z+=.019f*gain*sinf(20*wake+5.61f*t);
                    f.v+=.43f*gain*(y<0?-1:1);f.u-=.39f*gain;
                    f.foam+=.45f*gain*noise(xx*26,yy*36);
                }
            }
        }
        if(r.kind==Sea){
            float p=surge(x,y,t),d=crossShore(x,y),k=cosf(p);
            float a=min(1.5f,.29f+.118f*r.wind);
            float energy=.115f+.051f*sinf(.83f*x+.72f*t);
            float swell=energy*(k+.32f*cosf(2*p+.61f))+.054f*cosf(.632f*x+1.29f*y+1.631f*t);
            float swash=smooth((d+.41f)*.78f);
            f.z+=a*(swash*swell+(1-swash)*.066f*cosf(.28f*x+1.73f*t+offset))+.064f*sinf(.22f*x+1.41f*t);
            f.u=-.172f*a*k; f.v=-a*(.31f+.72f*k);
            float lace=fb(3*x-.81f*t,4*y+1.34f*t);
            f.foam=sat((.68f*k+.71f*lace+.16f*cosf(2*p)-.81f)*3.3f)
                *(.15f+.85f*smooth((7-d)*.31f))*smooth(r.wind*.3f);
            xx+=.113f*sinf(.74f*y+.32f*t);yy+=.18f*sinf(1.27f*x-.71f*t);
        }
        if(r.kind==Vessel){
            float d=dist(x,y)/radius;
            float gain=r.shake*radius*(r.style==2?.61f:1.f);
            float age=max(0.f,t-.16f);
            float pulse=.054f*sinf(t*6.7f)*expf(-.54f*age)*x/radius;
            f.z+=gain*pulse;
            for(int j=0;j<4;j++){
                float dt=t-.14f-j*1.19f;if(dt<0)continue;
                float q=dist(x/radius+.24f*cosf(j*2.68f),y/radius-.19f*sinf(j*2.19f));
                float w=q-dt*1.46f;
                f.z+=gain*.019f*expf(-sq(w*1.81f)-.76f*dt)*sinf(w*20.f)*smooth(dt*8);
                f.z-=gain*.009f*expf(-sq((2-q-dt*1.46f)*2)-.72f*dt)*sinf((2-q-dt*1.46f)*19)*smooth(dt);
            }
            f.z+=.016f*radius*expf(-abs(d-1)*51);
            f.u=.082f*r.shake*cosf(6.7f*t)*expf(-.58f*t)*(1-d);f.v=.24f*f.u;
        }
        if(r.kind==Rain){
            int i=int(floorf(x/.38f)),j=int(floorf(y/.38f));
            for(int a=i-1;a<=i+1;a++)for(int b=j-1;b<=j+1;b++){
                unsigned id=hash32(unsigned(a)*193499U+unsigned(b)*28737U+r.seed);
                float count=t*1.34f+rnd(id),phase=fract(count);
                id+=int(count)*530;
                float d=dist(x-(a+rnd(id+1))*.38f,y-(b+rnd(id+2))*.38f);
                float w=d-.302f*phase;
                if(abs(w)<.109f){
                    float k=expf(-sq(31*w)-1.87f*phase)*smooth(phase*28);
                    f.z+=.00413f*k*cosf(w*193);
                    f.u+=k*w;f.v-=k*w*.74f;
                }
            }
            return f;
        }
        for(auto &w:waves){
            float p=w.x*xx+w.y*yy-w.omega*t+w.phase;
            float a=w.amp*sinf(p);
            f.z+=a;
            if(r.kind!=Vessel){f.u+=.18f*a*w.omega;f.v+=.12f*a*w.omega;}
        }
        return f;
    }
    V pigment()const{
        if(r.kind==Sea)return V{.027f,.234f,.223f};
        if(r.kind==Lake)return V{.034f,.165f,.172f};
        if(r.kind==Vessel)return V{.12f,.27f,.27f};
        if(r.kind==Rain)return V{.074f,.109f,.14f};
        return mix(V{.027f,.162f,.127f},V{.443f,.224f,.061f},r.silt);
    }
};
