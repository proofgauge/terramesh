#pragma once
#include "objects.hpp"
struct Pixel{
    V base,radiance,coal;
    float depth;
    int material;
};
float Yvalue(V c){return dot(c,{.2126f,.7152f,.0722f});}
struct Stage:Maker{
    Rays set,held;
    V anchor,flame0;
    vector<Pixel> background;
    V axis,right,up,source;
    float radius,cd;
    int w,h;
    vector<Pixel> buffer;
    V meanRoom,meanFlux;
    Stage(Request r):Maker(r),w(r.w),h(r.h){
        static const float strength[]={1.24f,1.95f,1.05f,27.f,2.1f,41.f,.031f,96.f};
        static const float width[]={.0052f,.0091f,.0076f,.069f,.156f,.188f,.002f,.224f};
        cd=strength[kind];radius=width[kind];
        if(lamp()){cd*=size/.025f;radius*=size/.025f;}
        source=kind==Dust?V{1.f,.798f,.527f}:kind==Coal||kind==Incense?V{1.f,.106f,.012f}:
               kind==Fire||kind==Torch?V{1.f,.371f,.097f}:V{1.f,.421f,.15f};
        axis=unit(shot.at-shot.eye);right=unit(cross(axis,Z));up=cross(right,axis);
        set.bind(m,false);
        buffer.resize(w*h);
        #pragma omp parallel for schedule(dynamic,4)
        for(int y=0;y<h;y++)for(int x=0;x<w;x++){
            Pixel avg={{},{},{},100,0};
            for(int j=0;j<r.aa;j++)for(int i=0;i<r.aa;i++){
                V d=direction(x+(i+.5f)/r.aa,y+(j+.5f)/r.aa);
                Contact hit={80,{},{},{},0,-1};set.hit(shot.eye,d,hit);
                Pixel e=bake(hit,d);
                avg.base+=e.base;avg.radiance+=e.radiance;avg.coal+=e.coal;
                if(e.depth<avg.depth){avg.depth=e.depth;avg.material=e.material;}
            }
            float rate=1.f/(r.aa*r.aa);
            avg.base=avg.base*rate;avg.radiance=avg.radiance*rate;avg.coal=avg.coal*rate;
            buffer[y*w+x]=avg;
        }
        if(!carried.v.empty()){
            held.bind(carried,false);
            anchor=light;
            flame0=root;
            background=buffer;
        }
        double a=0,b=0;int count=0;
        for(auto &p:buffer)if(p.material==Stone||p.material==Floor||p.material==Plaster||p.material==Clay){
            a+=Yvalue(p.base);b+=Yvalue(p.radiance);count++;
        }
        meanRoom.x=a/max(count,1);meanFlux.x=b/max(count,1);
    }
    V direction(float i,float j)const{
        return unit(axis*len(shot.eye-shot.at)
                    +(right*(i-w*.5f)+up*(h*.5f-j))*(shot.span/w));
    }
    V project(V p)const{
        V d=p-shot.eye;float scale=w*len(shot.eye-shot.at)/(dot(d,axis)*shot.span);
        return {w*.5f+scale*dot(right,d),h*.5f-scale*dot(up,d),scale};
    }
    void carry(float t){
        if(carried.v.empty())return;
        // Trace the actual translated bundle. The camera follows net travel.
        float step=5.214f*t+.342f*r.seed;
        V move={.024f*sinf(step),.009f*cosf(step),.012f*sinf(2*step-.41f)};
        root=flame0+move;light=anchor+move;
        V top=project(root);
        int l=max(0,int(top.x-top.z*.198f)),b=max(0,int(top.y-top.z*.051f)),u=min(w,int(top.x+top.z*.178f));
        buffer=background;
        #pragma omp parallel for schedule(dynamic,8)
        for(int y=b;y<h;y++)for(int x=l;x<u;x++){
            int k=y*w+x;
            Pixel &q=buffer[k];
            V dir=direction(x+.5f,y+.5f);
            Contact a={q.depth,{},{},{},0,-1};
            held.hit(shot.eye-move,dir,a);
            if(a.mat>=0){
                a.p+=move;
                q=bake(a,dir);
            }
        }
    }
    float beam(V q)const{
        V a=q-root;
        float x=a.x+.887f*a.z,y=a.y-.492f*a.z;
        float width=.264f-.094f*a.z;
        float bar=abs(fract(x/.123f+.5f)-.5f);
        return smooth((width-abs(x))/.061f)*smooth((width*.76f-abs(y))/.062f)
            *smooth((1.36f-q.z)/.174f)*(.45f+.55f*smooth(bar*4.5f));
    }
    Pixel bake(Contact h,V d)const{
        V q=h.p,n=h.n,c=h.color,e={},a={};
        int k=h.mat;
        if(k<0)return {{.004f,.008f,.016f},{},{},h.t,k};
        if(k==Window){
            float a=.626f+q.z*.19f+noise(q.x*11,q.z*5)*.14f;
            return {kind==Dust?V{2.4f,1.98f,1.47f}*a:V{.056f,.099f,.185f}*a,{},{},h.t,k};
        }
        float freq=k==Clay||k==Wax||k==Oil||k==Metal?803:224;
        float x=q.x+.462f*q.z,y=q.y+.739f*q.z;
        float detail=noise(x*freq,y*freq);
        float spot=fb(x*53,y*53);
        float broad=fb(x*5.4f,y*5.4f);
        V grain={noise(x*89,y*103)-.5f,detail-.5f,spot-.5f};
        float spec=.017f,shininess=26;
        if(k==Stone||k==Plaster||k==Floor){
            float pores=smooth((.35f-detail)*4)*smooth((.468f-spot)*6);
            c=c*(.342f+.509f*broad+.45f*spot+.268f*detail-.29f*pores);
            n=unit(n+grain*.128f);
        }
        if(k==Clay||k==Ash){
            c=c*(.52f+.36f*spot+.48f*detail+.077f*sinf(q.z*1786+5*spot));
            n=unit(n+grain*.232f);spec=.032f;
        }
        if(k==Metal||k==Iron||k==Gold||k==Oil){
            n=unit(n+grain*(k==Oil?.016f:.175f));
            spec=k==Oil?.91f:k==Gold?1.14f:.468f;shininess=k==Oil?126:54;
            if(k!=Oil)c=c*(.17f+.75f*spot+.55f*detail);
        }
        if(k==Wax){c=c*(.768f+.26f*detail);spec=.063f;}
        if(k==Timber||k==Bark||k==Flax){
            float stripes=fb(x*294+q.z*.13f,y*75);
            c=c*(.16f+.74f*stripes+.6f*detail);
            if(k==Flax)c=c*(.657f+.351f*cosf(811*q.z+q.x*395+spot*4));
            n=unit(n+grain*.367f);
            float hot=smooth((kind==Torch?q.z-.819f:q.z-.122f)*12);
            if(k==Bark)e=V{1,.113f,.009f}*(hot*.57f*smooth((stripes-.53f)*5));
        }
        if(k==Charcoal||k==Ember){
            float v=cosf(h.foam),u=sinf(h.foam);
            float f=fb(173*(v*x+u*y)+h.foam,44*(v*y-u*x));
            float crack=smooth((.14f-abs(f-.47f))*10.f);
            float ash=smooth((.685f*spot+.315f*detail-.497f)*6);
            float heat=smooth((.586f-spot)*3.91f)*(.336f+.367f*sq(1-v));
            float seam=smooth((.18f-abs(f-.57f))*8);
            c=mix(c*.32f,rgb(0xb5a898),ash*ash)*(.369f+.73f*detail);
            n=unit(n+grain*.47f);
            float a=heat*(.196f+.81f*seam+.89f*crack*crack)*(.48f+detail);
            e=V{1.109f,.062f*a,.0041f}*a;
        }
        if(k==Redtip){e={2.91f,.078f,.007f};c=c*.013f;}
        if(k==Wick)c=c*.29f;
        V dl=light-q;
        float ds=dot(dl,dl),range=sqrtf(ds);
        V u=unit(dl),halfway=unit(u-d);
        V face=unit(cross(u,abs(u.z)<.9f?Z:Y)),up=cross(u,face);
        float view=sat(dot(n,u));
        if(k==Wax)view=.43f+.57f*view;
        int samples=r.view==1?22:12;
        float open=0;
        if(view>0&&k!=Redtip)for(int j=0;j<samples;j++){
            float a=golden*j;
            V target=dl+(face*cosf(a)+up*sinf(a))*(radius*sqrtf((j+.5f)/samples));
            if(!set.blocks(q+n*.000112f,unit(target),max(.00055f,len(target)-.0007f)))open+=1.f/samples;
        }
        float exposure=kind==Fire?.084f:kind==Torch?.092f:kind==Coal?.351f:kind==Stand?.343f:kind==Candle?.294f:kind==Lamp?.305f:1.f;
        float atten=cd*.084f*exposure/(ds+.0067f*cd);
        float bounce=.052f/(1+ds*1.8f);
        V reflection=c*view+white*(spec*powf(sat(dot(n,halfway)),shininess));
        V direct=source*((reflection*open+c*bounce)*atten);
        if(kind==Dust)direct=source*c*(beam(q)*(1.9f+.87f*n.z)+.13f);
        V skylight=V{.024f,.049f,.098f}*(.298f+.32f*sat(n.z)+.54f*sat(dot(n,unit(V{-.77f,.21f,1}))));
        a=c*(skylight+V{.015f,.009f,.004f});
        if(k==Wax)a+=V{.117f,.039f,.006f}*expf(-abs(q.z-root.z)*24);
        if(k==Charcoal||k==Ember)direct=direct*.31f;
        float ao=1;
        if(k==Stone||k==Floor){
            if(abs(q.z)<.000021f){
                float gap=kind==Candle?.056f:kind==Stand?.118f:kind==Coal?.176f:kind==Fire?.31f:kind==Incense?.05f:.034f;
                V c={(kind<=Stand?-.029f:kind==Torch?-.094f:0),0,0};
                if(kind!=Dust)ao*=.096f+.904f*smooth((len(q-c)-gap*.71f)/(gap*.961f));
                if(kind==Lamp||kind==Candle)ao*=1-.69f*expf(-sq(len(q-c)/(gap*1.39f)));
                for(V a:{V{.616f,.285f,.094f},V{.49f,.043f,.05f},V{-.586f,.32f,.067f},V{-.498f,-.163f,.05f}})
                    ao*=.19f+.81f*smooth((dist(q.x-a.x,q.y-a.y)-a.z*.819f)/a.z);
            }
            if(q.y>.64f){
                float v=abs(fract((q.z+.41f)/.214f)-.5f);
                ao*=.643f+.357f*smooth(v*7.3f);
            }
        }
        if(k==Clay&&kind==Lamp&&q.z<.048f&&abs(q.x)<.143f){
            ao*=.181f+.819f*smooth(q.z/.024f);
        }
        if(kind==Incense){a=a*1.87f;direct+=a*.279f;a=a*.721f;}
        if(kind==Torch&&k==Flax){
            a+=c*(.273f+.12f*n.z);direct+=c*source*.626f;
        }
        if(k==Wax)direct=direct*(.243f+.754f*smooth(q.z/.155f));
        return {a*ao,direct*ao,e,h.t,k};
    }
};
