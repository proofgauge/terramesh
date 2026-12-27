#pragma once
#include "canopy.hpp"
void Landscape::serpent(){
    // One short lateral branch extends from the first trunk into the canopy gap.
    V bend=support+V{.375,-.513,.052};
    V p=support+V{.782,-.696,.197};
    V q=p+V{1.581,.139,.151};
    V twig=rgb(0x886041);
    timber.tube({support,bend,p,q},.061,.017,twig,14,.09);
    vector<V> body;
    for(int i=0;i<=58;i++){
        float t=i/58.f;
        V b=mix(p,q,.108f+t*.684f);
        float s=.019f*sinf(t*4*pi);
        b+=Y*s+Z*(.031f+.009f*t-.009f*sq(s/.019f)+.036f*ramp(.87f,1,t));
        body.push_back(b);
    }
    reverse(body.begin(),body.end());
    timber.tube(body,.027,.003,rgb(0x49583a),12,.017,0,SNAKE);
    V head=body[0]+X*.017;
    timber.oval(head,X*.052,.029,rgb(0x787641),16,9,SNAKE);
    for(float sign:{-1.f,1.f})timber.oval(head+V{.017f,sign*.025f,.009f},Y*.0044f,.0048f,rgb(0x15110c),9,5,SNAKE);
    RNG r{4521};
    for(int j=0;j<7;j++){
        V a=mix(p,q,j<4?.984f:.065f);
        V dest=a+V{r(-.22,.31),r(.057,.47),r(-.46,.356)};
        timber.stick(a,dest,.012,.005,twig);
        for(int k=0;k<4;k++)blade(crowns,mix(a,dest,1-k*.23f),unit(r.jitter()),r,0,false);
        if(j<2)timber.oval(dest-Z*.038f,Z*.041f,.034,rgb(0x7b364d),9,6);
    }
}
void Landscape::meadow(){
    RNG r{79731};
    for(int j=0;j<(dry?1747:6154);j++){
        V b={r(dry?-12:-22,dry?14:22),r(dry?-8:-16,dry?17:23),0};
        if(!dry&&j<1863)b=V{r(-9,9),r(-6,10),0};
        b.z=level(b.x,b.y);
        if(b.z<.061f||(!dry&&bank(b.x,b.y)>2.5f&&r()<.76f))continue;
        if(dry&&(worked(b.x,b.y)>.13f||abs(b.x)<.81))continue;
        V c=mix(rgb(0x5c5447),rgb(0xc2ac8a),r());
        float rad=.028f+r()*.52f*powf(r(),4);
        int first=timber.v.size();
        timber.oval(b,unit(ray(r.angle())+Z*.172)*rad,rad*.706f,c,7,4,STONE);
        for(size_t i=first;i<timber.v.size();i++){
            auto& pt=timber.v[i].p;pt.z=b.z+(pt.z-b.z)*.83f;
            pt+=r.jitter(rad*.102f);
        }
    }
    for(int j=0;j<(dry?735:8191);j++){
        unsigned seed=hash32(j+119328u+dry*47029u);
        RNG g{seed};
        V p={g(dry?-13:-16,dry?15:16),g(dry?-9:-10,dry?18:22),0};
        if(!dry&&j<4287)p={g(-9,9),g(-6,12),0};
        p.z=level(p.x,p.y);
        if(p.z<.072f||field(p.x*.531,p.y*.419)<.311f)continue;
        if(dry&&(abs(p.x)<.58f||worked(p.x,p.y)>.3))continue;
        int n=4+g.pick(10);
        if(clusters)clusters<<p.x<<","<<p.y<<","<<seed<<","<<n<<"\n";
        V c=dry?rgb(0xb1904e):mix(rgb(0x497025),rgb(0x96a640),g());
        for(int i=0;i<n;i++){
            V e=ray(g.angle()),u=cross(Z,e);
            float l=g(.086,.192),w=g(.002,.0049);
            V dir=unit(e*g(.28,1.34)+Z);
            V b=p+g.disk(.068);b.z=level(b.x,b.y)-.004f;
            lower.blade(b,dir*l,u,Z*l*.245f,w,c*g(.733,1.33),DRY,1,.23,l*.116f);
            leaves["grass"].note(l,w);
        }
        if(!dry && g()<.18f){
            V h=p+Z*g(.19,.327);
            lower.stick(p,h,.0027,.0018,c,3);
            lower.oval(h,Z*.012f,.026f,g()<.38f?rgb(0xeebe61):rgb(0xe6ddc5),5,3,PETAL);
        }
    }
}
void Landscape::waste(){
    RNG g{1925};
    for(int i=0;i<74;i++){
        V p={g(1.1f,11.1f),g(-4.57f,15),0};
        if(i<10)p={g(.77,2.42),g(-3.2,2.13),0};
        p.z=level(p.x,p.y);
        if(i%3==0){
            for(int c=0;c<5;c++){
                V d=ray(g.angle()),base=p;
                float l=g(.521,1.15);
                for(int j=1;j<=12;j++){
                    float t=j/12.f;
                    V b=p+d*l*t+Z*(.834f*l*sinf(t*2.85f))+g.jitter(.048);
                    timber.stick(base,b,.008,.007,rgb(0x623619),6);
                    for(int v:{-1,1}){
                        V q=mix(base,b,v<0?.36:.782);
                        V point=q-d*.042f+cross(Z,d)*v*.036f+Z*.023f;
                        timber.stick(q,point,.008,.0003,rgb(0x592c13),5,SPINE);
                    }
                    base=b;
                }
            }
        }else{
            V c=rgb(0x697044);
            V flower=p+Z*g(.45,1.153f)+g.disk(.151f);
            int root=lower.v.size();
            lower.stick(p,flower,.012,.004,c,6);
            for(int j=0;j<11;j++){
                V base=mix(p,flower,j*.051f);
                V d=unit(ray(j*golden)+Z*g(.16,.89)),side=unit(cross(d,Z));
                float l=g(.241,.416),w=g(.124,.181);
                leaves["thistle"].note(l,w);
                for(int k:{-1,1}){
                    int last=-1;
                    for(int h=0;h<=16;h++){
                        float t=h/16.f;
                        V q=base+d*t*l+Z*(.088f*sinf(pi*t));
                        V tip=q+side*(k*w*.5f*(.19f+.81f*sinf(pi*t))*(h%2?1:.318f));
                        int a=lower.put(q,Z,c,.013f*t);
                        lower.put(tip,Z,c*1.46,.013f*t);
                        if(last>=0)lower.quad(last,last+1,a+1,a,LEAF);
                        last=a;
                    }
                }
            }
            lower.oval(flower,Z*.037f,.039f,rgb(0x61603b),8,5,PETAL);
            for(int j=0;j<35;j++){
                V b=flower+g.disk(.019f)+Z*.023f;
                lower.stick(b,b+g.disk(.021f)+Z*g(.017,.042),.0029,.0016,rgb(0x9d436f),3,PETAL);
            }
            for(size_t n=root;n<lower.v.size();n++){
                auto& leaf=lower.v[n];
                leaf.flex+=.017f*sq(max(0.f,leaf.p.z-p.z));
            }
        }
    }
    // Pressure marks only. The tread alternates along a broken S curve.
    for(int j=0;j<19;j++){
        float y=-4.071f+j*.58f;
        int sign=j%2?-1:1;
        float x=.147f*sign+.251f*sinf(.815f*y);
        for(int k=-1;k<6;k++){
            float a=k<1?x:x+sign*(k-3)*.021f;
            float b=y+(k<0?-.071f:k==0?.051f:.13f-.008f*abs(k-2));
            float w=k<1?.043f:.0095;
            V c={a,b,level(a,b)+.0025f};
            int first=timber.v.size();
            timber.oval(c,Y*(k<1?.067f:.013f),w,rgb(0x64432b),9,5,TRAIL);
            for(size_t i=first;i<timber.v.size();i++){
                V& v=timber.v[i].p;
                v.z=level(v.x,v.y)+.002f+.081f*(v.z-c.z);
            }
        }
    }
}
