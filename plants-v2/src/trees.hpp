#pragma once
#include "foliage.hpp"

struct Tree {
    Model& model;
    Mesh& m;
    RNG r;
    string id,season;
    int lod,nBrush=0;
    V wood;
    float age;
    Tree(Model& model):model(model),m(model.part[0]),r{model.seed},id(model.name),season(model.season),lod(model.lod),age(model.age){
        wood=rgb(id=="fig"?0xccc8b9:id=="olive"?0x76634e:id=="acacia"?0x53402e:id=="tamarisk"?0x784233:0x65513a);
    }
    void templates(){
        nBrush=id=="poplar"?6:id=="fig"?8:id=="acacia"?4:id=="olive"?14:id=="grape"?8:6;
        for(int i=0;i<nBrush;i++){
            Mesh& b=model.part.emplace_back();
            RNG g{hash32(model.seed+i+123456)};
            float a=mix(-.75f,1.6f,(i+.5f)/nBrush);
            if(id=="olive")oliveSpray(b,g,lod,season,a);
            else if(id=="fig"||id=="poplar"||id=="grape")broadSpray(b,g,lod,id,season,a);
            else fineSpray(b,g,lod,id,season);
        }
    }
    void brush(V p,float a,float size=1){
        float jitter=r(.87,1.14);
        if(id=="olive" || id=="fig")jitter=1+(jitter-1)*.40f;
        model.place(1+r.pick(nBrush),p,a,size*jitter);
    }
    // The same skeleton and random samples are used at all three resolutions.
    // Thickness decreases by sqrt(children) at a fork, then tapers.
    vector<V> arm(V p,V q,float r0,float r1,float kink,float sag=0,float twist=0){
        int n=r0>.19?18:r0>.09?11:r0>.035?6:4;
        uint32_t seed=hash32(r.seed++);
        RNG g{seed};
        V d=q-p,bend=g.jitter(kink*len(d)),bend2=g.jitter(.48f*kink*len(d));
        vector<V> a;
        for(int i=0;i<=n;i++){
            float t=float(i)/n;
            a.push_back(mix(p,q,t)+(bend+Z*sag)*sinf(pi*t)+bend2*sinf(t*tau)
                        +g.jitter(kink*.084f*len(d))*sinf(pi*t));
        }
        int ns=r0>.16?44:r0>.095?22:r0>.043?13:7;
        if(lod==1)ns=max(5,ns*2/3);
        if(lod==2){
            ns=max(3,ns/3);
            vector<V> l={p,a[n/2],q};
            if(n>4)l.insert(l.begin()+2,a[(2*a.size()-1)/3]);
            m.tube(l,r0,r1,wood*g(.81,1.18),ns,.07f);
            return a;
        }
        float rib=r0>.04f?(id=="olive"?.33f:id=="fig"?.019f:.16f):.04f;
        m.tube(a,r0,r1,wood*(id=="fig"?g(.938,1.069):g(.81,1.18)),ns,rib,g.angle(),BARK,twist,.77);
        return a;
    }
    void roots(float rad,float radius){
        int num=9+r.pick(4);
        for(int i=0;i<num;i++){
            V dir=ray(tau*i/num+r(-.22,.22));
            V side=cross(Z,dir);
            float top=r(.62f,1.35f), reach=radius*r(.55f,.95f),swerve=r(-.24,.24);
            float base=rad*r(.21f,.33f);
            float ph=r.angle();
            if(id=="olive"){
                reach*=.78f;
                base*=.734f;
            }
            vector<V> path;
            int count=lod==2?6:18;
            for(int j=0;j<=count;j++){
                float t=float(j)/count;
                V q=dir*mix(.43f*rad,reach,t)+side*(reach*swerve*t*sinf(5*t+ph));
                float z=rad*(top*powf(1-t,4.6f)+.074f-.34f*t);
                if(id=="olive"){
                    q+=dir*rad*(.106f+.11f*sinf(4*t+ph))*(1-t);
                    z=rad*(top*powf(1-t,3.97f)+.037f-.245f*t-.481f*t*t+.064f*sinf(ph+9*t)*t);
                }
                path.push_back(q+Z*z);
            }
            m.tube(path,base,.006f,wood*r(.76,1.15),lod==2?5:16,.19f,ph,BARK,.5f,1.22f);
        }
    }
    V bole(float h,float rad,float old){
        bool olive=id=="olive";
        int rings=lod==2?14:lod==1?34:64;
        int cols=lod==2?32:lod==1?72:152;
        V lean=r.disk(h*.14),sway=r.disk(rad*.46);
        float spin=r(-1.7,-.96)*(olive?(.65f+old):.42f);
        sway=sway*(olive?.59f:.44f);
        auto backbone=[&](float t){return Z*(t*h)+lean*t+sway*(sinf(t*5.8f)*smooth(t*3.7f));};
        vector<V> path;
        for(int i=0;i<=rings;i++)path.push_back(backbone(mix(-.052f,1.f,float(i)/rings)));
        if(olive)path[0].z-=.16f*rad;
        m.tube(path,rad*(olive?1.103f:1.25f),rad*.63f,wood,cols,olive?.39f+old*.19f:id=="fig"?.022f:.14f,r.angle(),BARK,spin,olive?.575f:.42f);
        if(olive){
            int ropes=int(3+9*old);
            for(int j=0;j<ropes;j++){
                float a=tau*(j+r(-.28,.28))/ropes,tw=spin*r(-1.1,-.66);
                float size=rad*r(.15,.34)*(.7f+old*.53f);
                vector<V> l;
                float off=r(-.12,.07), ph=r.angle();
                for(int k=0;k<=rings;k++){
                    float t=float(k)/rings;
                    float d=.65f+.231f*powf(1-t,6)+off+.15f*sinf(ph+t*7);
                    l.push_back(backbone(t)+ray(a+tw*t+.22f*sinf(ph+t*4.2f))*(d*rad)-Z*(rad*.33f*powf(1-t,8)));
                }
                m.tube(l,size*1.04f,size*.4f,wood*r(.73,1.26),cols/4,.36,r.angle(),BARK,tw);
            }
            // Raised lips around old pruning scars and eroded fissures.
            for(int j=0;j<3+old*6;j++){
                float a=r.angle(),t=r(.22,.81),sz=r(.085,.235)*rad;
                V n=ray(a),side=cross(Z,n),p=backbone(t)+n*rad*.84f;
                vector<V> lip;
                for(int k=0;k<=18;k++){
                    float u=tau*k/18;
                    lip.push_back(p+side*(sz*cosf(u))+Z*(sz*1.55f*sinf(u))+n*(sz*.16f*sinf(3*u)));
                }
                m.tube(lip,sz*.37f,sz*.37f,wood*1.15f,8,.2f);
                m.oval(p-n*sz*.12f,Z*sz*1.42f,sz*.82f,wood*.29f,10,6,BARK);
            }
        }
        roots(rad,rad*(olive?3.3f:3.9f));
        return path.back();
    }
    void fork(V p,V dir,float L,float radius,int depth){
        bool ac=id=="acacia",fig=id=="fig",tamar=id=="tamarisk";
        int n=fig&&depth==1?2:3;
        float rr=radius/sqrtf(float(n));
        float ph=atan2f(dir.y,dir.x)+r(-.26,.26);
        for(int i=0;i<n;i++){
            float a=ph+(i==0?0:(i==1?1:-1)*r(.72,1.62));
            V e=ray(a);
            float dz=i==0?r(.4,1.45):r(-.63,.88);
            if(ac)dz=clamp((3.84f-p.z)/L*.43f+r(-.2,.23),-.26f,.84f);
            if(tamar)dz-=.38f;
            V v=unit(dir*.47f+e+Z*dz);
            V q=p+v*(L*r(.7,1.37));
            if(q.z<(tamar?.45f:1.07f))q.z=p.z+.12f;
            auto branch=arm(p,q,rr*1.19f,rr*.57f,.16f,tamar?.11f:0,.47);
            if(depth>1)fork(q,v,L*.64f,rr*.69f,depth-1);
            else {
                brush(q,a);
                if(!fig && !tamar){
                    // Short vegetative shoots along the last internode.
                    V b=branch[branch.size()/2];
                    V end=b+ray(a+1.63f)*.17f+Z*.15f;
                    arm(b,end,rr*.61f,.003,.08f);
                    brush(end,a+1.63f);
                }
            }
        }
    }
    void spreading(){
        bool ac=id=="acacia",fig=id=="fig",tamar=id=="tamarisk",olive=id=="olive";
        float old=sat(sqrtf(age/1000)),h=olive?1.43f:fig?1.06f:ac?1.39f:.47f;
        float radius=olive?.055f+.61f*old:fig?.247f:ac?.213f:.122f;
        int n=olive?(age<50?4:7):fig?6:ac?9:10;
        V top=bole(h,radius,old);
        float ph=r.angle();
        for(int j=0;j<n;j++){
            float a=ph+j*golden+r(-.2,.2);
            V e=ray(a);
            V p=top-Z*r(.02f,h*.21f);
            if(tamar)p=Z*.2f;
            float x=ac?r(1.16f,2.67f):tamar?r(.42f,1.31f):r(.76f,1.69f);
            float z=ac?r(1.46f,2.12f):tamar?r(1.36f,2.28f):r(.48f,1.18f);
            if(j%4==0){x*=.41f;z*=ac?1.08f:1.65f;}
            V q=p+e*x+Z*z;
            float thick=radius*r(.9,1.24)/sqrtf(float(n));
            auto branch=arm(p,q,thick*1.29f,thick*.56f,.16,-.15f,r(-1.1,1.1));
            V d=unit(q-p);
            fork(q,d,ac?1.04f:tamar?.62f:.79f,thick*.78f,3);
            if(olive||fig||ac){
                V b=branch[(2*branch.size()-1)/3],v=ray(a-1.4f);
                V u=b+v*r(.39,.88)+Z*r(.2,.81);
                arm(b,u,thick*.54f,thick*.27f,.16);
                fork(u,unit(v+Z*.45f),.51f,thick*.39f,2);
            }
        }
    }
    void column(){
        bool c=id=="cypress";
        float h=c?12:13;
        float rad=h*(c?.0125f:.019f);
        V lean=r.disk(.31);
        auto axis=[&](float t){return lean*t+Z*h*t+X*(.046f*sinf(7*t));};
        vector<V> path;
        for(int i=0;i<=45;i++)path.push_back(axis(i/45.f));
        m.tube(path,rad*1.35f,.009,wood,lod==2?9:42,.19,r.angle(),BARK,.62,.64f);
        roots(rad,rad*4);
        int count=c?187:65;
        for(int j=0;j<count;j++){
            float t=mix(c?.048f:.17f,.989f,(j+r())/count);
            float a=j*golden+r(-.23,.23);
            float w=(c?.68f:1.38f)*powf(max(.004f,sinf(pi*powf(t,.74f))),.57f)*r(.74,1.21);
            float rise=min(h*(1-t),r(.97f,2.05f)*(c?.58f:1.64f));
            if(c){
                float tip=smooth((t-.833f)/.17f);
                rise=min(rise,h*(1-t)*.43f);
                w=min(w*(1+.075f*(1-tip)),(1-t)*h*.385f);
            }
            V p=axis(t),q=p+ray(a)*w+Z*rise;
            V b=mix(p,q,.41f)+ray(a)*(w*.22f)-Z*rise*.09f;
            float width=.014f+(1-t)*(c?.014f:.065f);
            m.tube({p,b,q},width,.003,wood,lod==2?3:7);
            for(int k=0;k<(c?5:11);k++){
                float f=(k+.38f)/(c?5:11);
                V y=mix(b,q,f);
                float ang=a+r(-1.74,1.74);
                V tip=y+ray(ang)*(w*r(.13,c?.339:.48))+Z*rise*r(.12,.38);
                arm(y,tip,width*.36f,.0035f,.08);
                float taper=c?min(1.f,max(.034f,(h-tip.z)*.761f)):1.f;
                brush(tip,ang,min(1.f,.16f+w*(c?1.81f:.96f))*taper);
            }
        }
        if(c){
            // The leader emerges through the shells and sweeps very slightly east.
            for(auto& node:model.nodes)if(node.mesh)node.base.x+=.193f*powf(sat((node.base.z-10.54f)/1.46f),2);
            for(auto& v:m.v)v.p.x+=.193f*powf(sat((v.p.z-10.54f)/1.46f),2);
            V col=rgb(0x3c582f);
            V top=axis(1)+X*.193f;
            m.tube({top-Z*.144f,top,top+X*.032f+Z*.153f},.019,.0018,col,7,.05,0,SCALE);
            for(int j=0;j<38;j++){
                float t=j/38.f;V e=ray(golden*j);
                m.blade(top+Z*(t*.248f-.124f)+X*(.032f*t),e*(.076f*(1-t))+Z*(.106f-.08f*t),
                    cross(Z,e),Z*.009f,.036f-.03f*t,col,SCALE,lod?1:3);
            }
        }
    }
    void fruitBunch(V p){
        V c=season=="spring"?rgb(0x9da631):season=="autumn"?rgb(0x543658):rgb(0x514573);
        V end=p-Z*.195f; m.stick(p,end,.002,.001,wood);
        for(int j=0;j<49;j++){
            float t=float(j)/49;
            float radius=.042f*powf(1-t,.58f);
            V b=mix(p,end,.19f+.81f*t)+ray(j*golden)*radius;
            m.oval(b,-Z*.012f,.0104,c*r(.67,1.37),lod?5:9,lod?3:6);
        }
    }
    void grape(){
        V p=bole(.65f,.068f,.15f);
        for(int j=0;j<6;j++){
            float a=j*golden; V q=p+ray(a)*r(.39,.78)+Z*r(.05,.36);
            auto path=arm(p,q,.042,.012,.24f);
            for(int k=0;k<5;k++){
                V y=path[(k+1)*(path.size()-1)/5];brush(y,a+r(-1.37,1.37));
                if(k%3==1 && season!="winter")fruitBunch(y);
            }
        }
    }
    void generate(){
        templates();
        if(id=="cypress"||id=="poplar")column();
        else if(id=="grape")grape();
        else spreading();
    }
};
