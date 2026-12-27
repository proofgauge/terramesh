#pragma once
#include "tree.hpp"

void block(Mesh& m,V p,V size,V color,int mat=STONE){
    V a=size*.5f;
    for(int t:{-1,1})for(int i=0;i<3;i++){
        V n=i==0?X:i==1?Y:Z;
        V u=i==0?Y:i==1?Z:X;
        n=n*t;
        V v=cross(n,u);
        int k=m.put(p+(n-u-v)*a,n,color);
        m.put(p+(n+u-v)*a,n,color);
        m.put(p+(n+u+v)*a,n,color);
        m.put(p+(n-u+v)*a,n,color);
        m.quad(k,k+1,k+2,k+3,mat);
    }
}
void stones(Mesh& m,V p,V u,int bays,int layers,float w,RNG& g){
    V color=rgb(0xd2bd97);
    for(int r=0;r<layers;r++)for(int i=0;i<bays;i++){
        V c=p+u*((i+.5f*(r%2))*w)+Z*(.114f+r*.231f);
        V dim=V{w+.012f,.484f,.245f}+g.jitter(.03);
        if(u.y>.5f)swap(dim.x,dim.y);
        // Recess the dry joint, leaving an irregular exposed face.
        V tint=color*g(.54,1.09);
        block(m,c,dim*.95f,tint*.688f);
        int first=m.v.size();
        V d=unit(u+Z*g(-.043,.043));
        m.oval(c,d*(w*.538f),.274f,tint,8,5,STONE);
        for(size_t k=first;k<m.v.size();k++){
            m.v[k].p.z=c.z+(m.v[k].p.z-c.z)*.486f;
            m.v[k].p+=g.jitter(.016f);
        }
    }
}
void Orchard::populate(){
    RNG r{1121};
    for(int i=0;i<6;i++){
        int j=i%3;
        auto& a=data.emplace_back("olive",j==0?18:j==1?200:1000,5,"summer",271+71*i,i>=3);
        Tree tree(*this,a,j);
    }
    auto& ground=data.emplace_back("press",0,4,"summer",15991,0);
    auto& m=ground.part[0];
    int ids[]={1,2,1,0,4,3,5,4,5,4,3,5};
    for(int i=0;i<12;i++){
        V p=V{(float(i%4)-1.5f)*6.55f,(i/4)*6.37f,0}+r.disk(.52f);
        objects.push_back({&data[ids[i]],p,i==1?.07f:r.angle(),1,1});
        for(int j=0;j<27;j++){
            float w=r(.039,.162);
            V c=p+ray(r.angle())*r(.69f,2.1f);
            m.oval(c,ray(r.angle())*(w*1.63f),w*.69f,rgb(0xb6a289)*r(.53,1.21),7,4,STONE);
        }
        for(int j=0;j<488;j++){
            V e=ray(r.angle()),c=p+r.disk(3.2f)+Z*.004f;
            m.blade(c,e*r(.051,.101),cross(Z,e),Z*.009f,r(.012,.021),
                    mix(rgb(0x655339),rgb(0xc6b367),r()),DRY,1);
        }
    }
    stones(m,{-12.4,-4,0},Y,31,3,.677,r);
    stones(m,{12.8,-4,0},Y,31,3,.677,r);
    stones(m,{-12.53,19.38,0},X,37,3,.702,r);
    stones(m,{8.69,-3.76,0},X,6,3,.661,r);
    V door{2.2,15.21,0};
    for(int s:{-1,1}){
        stones(m,door+X*(s<0?-3.61f:1.24f),X,5,14,.571,r);
        stones(m,door+X*(s*3.62f),Y,7,14,.566,r);
    }
    stones(m,door-X*3.65f+Y*3.63f,X,14,14,.55,r);
    block(m,door+Z*2.442f,{2.782,.724,.291},rgb(0xc8b28b));
    block(m,door+Z*2.898f,{2.769,.595,.648},rgb(0xab9273));
    block(m,door+Z*3.33f+Y*1.752f,{8.41,4.59,.255},rgb(0x957352));
    for(int i=-6;i<=6;i++)block(m,door+V{i*.584f,-.183f,3.182f},{.164,.66,.174},brown*.71f);
    for(int t:{-1,1}){
        block(m,door+V{t*1.176f,-.121f,1.16},{.657,.36,2.32},rgb(0x92816a));
        for(int k=0;k<5;k++){
            V jamb=door+V{t*1.127f,-.318f,.229f+k*.461f};
            block(m,jamb,{.614,.214,.458},rgb(0xd4bc99)*(.8f+.14f*cosf(3*k+t)));
        }
    }
    for(int i=0;i<7;i++)block(m,door+V{-.797f+.058f*i,.175f*i,1.15},{.106,.184,2.326},brown*r(.42,.97));
    for(float z:{.49f,1.82f})m.stick(door+V{-.707f,-.07f,z},door+V{-.382f,1.076f,z},.048,.048,brown*.35f,5,MATTE);
    block(m,door+V{0,-.182f,.046f},{1.686,.776,.093},rgb(0xc6a887));
    block(m,door+V{0,-.179f,2.464f},{2.954,.663,.335},rgb(0xceb992));
    // A round crushing stone with a square timber axle beside the press.
    V wheel=door+V{2.35f,-.799f,.589f};
    m.tube({wheel-Y*.177f,wheel+Y*.177f},.589f,.589f,rgb(0xa3957d),32,.027f,0,STONE);
    block(m,wheel,{.214f,1.07f,.214f},brown*.573f);
    block(m,wheel-Y*.56f,{.286,.063,.287},brown*.362f);
    block(m,door+V{0,2.2f,1.295f},{3.31,.12,2.68},rgb(0x1d160d));
    for(int j=0;j<10378;j++){
        V p=r.disk(17)+Y*5;
        if(abs(p.x-.37f*sinf(.415f*p.y))<r(.781f,1.51f))continue;
        float L=r(.046,.211);
        V c=mix(rgb(0x988251),rgb(0xbcb468),r());
        for(int i=0;i<4;i++){
            V d=ray(r.angle());
            m.blade(p,(Z+d*r(.11,.86))*L,cross(Z,d),Z*L*.21f,.015,c,DRY,1);
        }
    }
    objects.push_back({&ground,{},0,1,0});
}
struct Wave {
    V dir;
    float offset;
    V value(float a)const{return dir*sinf(a+offset);}
};
float weights(float time){return time*tau/5;}
struct Wind {
    V dir;
    float gain,phase;
    Wind(const Model& m,float strength,V at,float angle):dir(ray(angle)),gain(strength),phase(-dot(at,dir)*.834f){}
    Wave root(V p,float flex=0)const{
        float f=sat((p.z-.61f)/4.1f);
        return {dir*(.047f*gain*f*f),phase-.344f};
    }
    Wave local(V p,float flex,int j)const{
        float d=len(p);
        return {(V{.69,.28,.41}*(d*.047f)+Z*(flex*.627f))*gain,phase+.183f*sinf(j*3.1f)};
    }
    float lean(V p,float t)const{return 0;}
};
