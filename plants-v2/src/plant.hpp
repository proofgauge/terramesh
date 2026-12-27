#pragma once
#include "trees.hpp"
#include "herbs.hpp"

Model build(string species,float age,float height,string season,unsigned seed,int lod){
    Model a(species,age,height,season,seed,lod);
    if(species=="palm")palm(a);
    else if(species=="thorn")bramble(a);
    else if(species=="dry_grass"||species=="spring_grass"||species=="wheat"||species=="reed")grasses(a);
    else Tree(a).generate();
    a.fit();
    a.dimensionLeaves();
    return a;
}
struct Rot {
    float c,s;
    Rot(float angle):c(cosf(angle)),s(sinf(angle)){}
    V operator()(V v) const {return {c*v.x-s*v.y,s*v.x+c*v.y,v.z};}
};
struct Wave {
    // Three harmonics, each with sine and cosine coefficients.
    V d[6]{};
    V value(const array<float,6>& w) const {
        V sum; for(int j=0;j<6;j++)sum+=d[j]*w[j];return sum;
    }
    void set(int i,V axis,float phase){
        d[i*2]=axis*cosf(phase);d[i*2+1]=axis*sinf(phase);
    }
};
array<float,6> weights(float t){
    float a=t*tau/4;
    return {sinf(a),cosf(a),sinf(3*a),cosf(3*a),sinf(9*a),cosf(9*a)};
}
struct Wind {
    V origin,dir,side;
    float height,gain,phase,compliance;
    Wind(const Model& a,float wind,V o={},float angle=0):
        origin(o),dir(ray(angle)),side(ray(angle+pi/2)),height(a.height),
        gain(wind*.333333f),phase(dot(o,dir)*(-.91f)),compliance(.017f){
        if(a.name=="palm")compliance=.011f;
        if(a.name=="dry_grass"||a.name=="spring_grass"||a.name=="reed"||a.name=="wheat")compliance=.122f;
    }
    float lean(V base,float time) const {
        if(compliance<.1f)return 0;
        float a=tau*time/4,ph=phase-.91f*dot(base,dir);
        return gain*(.143f*sinf(a+ph)+.046f*sinf(3*a+2*ph+.7f));
    }
    Wave root(V pos,float flutter=0) const {
        Wave w;
        float f=sat(pos.z/height), amp=height*gain*compliance*f*f;
        float g=phase-.91f*dot(pos,dir);
        w.set(0,dir*amp+side*(amp*.13f),phase-.29f*f+g*.13f);
        w.set(1,(dir+Z*(-.21f))*(amp*.37f),g*1.7f+pos.z*1.31f);
        w.set(2,(side+Z)*(.63f*flutter*gain),g*3+4*pos.z);
        return w;
    }
    Wave local(V p,float flex,int part)const{
        float k=part*2.21f, ph=k+p.x*3.1f+p.y*2;
        float size=len(p),amp=min(1.f,size)*gain;
        Wave w;
        w.set(1,(Y+Z*.59f)*(amp*.021f),k+phase*1.7f);
        w.set(2,(Z+Y*.42f)*(gain*(.54f*flex+.0028f*min(size,1.f))),ph*2+phase*3);
        return w;
    }
    Wave at(V p,float flex,int part)const{return part?local(p,flex,part):root(p,flex);}
};
