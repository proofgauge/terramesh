#pragma once
#include "core.hpp"
#include <map>
#include <string>
#include <fstream>
#include <iostream>
#include <cassert>
constexpr V W={1,1,1};
float sq(float a){return a*a;}
float ramp(float a,float b,float x){return smooth((x-a)/(b-a));}
float noise(float x,float y,int seed=0){
    int i=floorf(x),j=floorf(y);
    float dx=smooth(x-i),dy=smooth(y-j);
    auto sample=[&](int x,int y){return (hash32(x*9156491u+546549u*y+seed)>>8)/16777216.f;};
    return mix(mix(sample(i,j),sample(i+1,j),dx),mix(sample(i,j+1),sample(i+1,j+1),dx),dy);
}
float field(float x,float y,int n=4){
    float sum=0,g=.533f;
    for(int i=0;i<n;i++){
        sum+=g*noise(x,y,3029*i);
        float u=x*1.6f+y*1.31f;
        y=1.6f*y-1.31f*x+12;x=u+3.7f;g*=.5f;
    }
    return sum;
}
float river(int j,float t){
    const float slopes[]={-1.033f,-.254f,.352f,.972f};
    return slopes[j]*t+1.432f*sinf(.363f*t+.81f*j)*smooth(t*.2f)+.32f*sinf(.83f*t+j)*smooth(t*.1f);
}
float bank(float x,float y){
    if(y>=0)return abs(x-1.57f*sinf(y*.31f)-.745f*sinf(.824f*y))-2.34f-.28f*sinf(y);
    float b=1e3;
    for(int j=0;j<4;j++)b=min(b,abs(x-river(j,-y))-(j==0||j==3?1.434f:1.103f)-.181f*sinf(j*1.93f-y));
    return b-.984f*(1-ramp(0,5,-y));
}
float furrow(float x,float y){
    float bend=x-.22f*y+.2f*sinf(.86f*y)+.11f*noise(3*x,1.7f*y);
    return sinf(10.263f*bend+sin(.69f*x))*.63f+.37f*cosf(20.526f*bend+1.4f);
}
float worked(float x,float y){
    return smooth((-x-1.07f-.262f*y)*1.3f)*smooth(11.f+x)*smooth(9.31f-y)*smooth(y+6.52f);
}
float shape(float x,float y,bool dry){
    float h=field(x*.155f,y*.168f,5);
    float dist=hypotf(x,y);
    if(dry){
        float trench=(.052f+.086f*noise(x*2.64,y*1.144f))*furrow(x,y)*worked(x,y);
        return .057f+trench+.285f*h+.063f*field(x*2.3f,y*2.3f)+.16f*sinf(.64f*x+.37f*y)
               +smooth((dist-7)/23)*sq(.43f+h)*3.23f;
    }
    float d=bank(x,y)+.485f*(field(x*.83f,y*.75f)-.479f);
    float z=.466f+2.744f*sq(h)+(.16f+.68f*smooth((dist-14)/14.f))*field(x*3,y*3);
    float rim=powf(smooth((dist-12)/25),1.6f)*(.8f+sq(field(.093*x,.124*y))*16+3.151f*field(x*.29f,y*.28f));
    return -.457f+.752f*ramp(-.672f,.763f,d)+ramp(.35f,7.851f,d)*(z+rim);
}

struct Record {
    string kind;
    int n=0;
    float minL=1e7,maxL=0,minW=1e7,maxW=0;
    void note(float l,float w){
        n++;minL=min(minL,l);maxL=max(maxL,l);minW=min(minW,w);maxW=max(maxW,w);
    }
};
struct Landscape {
    bool dry;
    int nx,ny;
    float left,south,dx;
    Mesh floor,water,timber,crowns,lower,remote;
    vector<Mesh*> layers{&floor,&water,&timber,&crowns,&lower,&remote};
    RNG rng{487214};
    map<string,Record> leaves;
    ofstream trees,clusters;
    V support{};
    int count=0;
    explicit Landscape(bool dry,bool log):dry(dry){
        if(log){
            string id=dry?"outer":"inner";
            if(!dry){trees.open("work/trees.csv");trees<<"id,species,lod,x_m,y_m,z_m,height_m,foliage_vertices,seed\n";}
            clusters.open("work/"+id+"-plants.csv");
            clusters<<"x_m,y_m,seed,blades\n";
        }
        nx=dry?350:368;ny=dry?350:346;
        left=dry?-17.5:-36.8;south=dry?-13:-29.8;dx=dry?.1f:.20f;
        terrain();
        if(!dry)woodland();
        meadow();
        if(dry)waste();else serpent();
        if(log){
            ofstream out("work/"+string(dry?"outer":"inner")+"-leaves.csv");
            out<<"kind,blades,min_length_mm,max_length_mm,min_width_mm,max_width_mm\n";
            for(auto& [key,r]:leaves)out<<key<<","<<r.n<<","<<1000*r.minL<<","<<1000*r.maxL<<","<<1000*r.minW<<","<<1000*r.maxW<<"\n";
        }
    }
    V soil(float x,float y,float z){
        float t=field(x*.58f,y*.874f)+.32f*field(x*9,y*8)-.12f;
        if(dry)return mix(mix(rgb(0x825a3a),rgb(0xc8a576),t),rgb(0x663a24)*(.65f+.57f*t),worked(x,y)*.8f);
        V c=mix(rgb(0x52542b),rgb(0xa5aa52),smooth((t-.25f)*2.3f));
        c=mix(c,rgb(0x655430),.71f*field(x*1.4f,y*1.7f));
        c=mix(c,mix(rgb(0x9b8864),rgb(0xcbb895),t),1-ramp(.135f,.362f,z));
        return mix(c,rgb(0x787360),ramp(2,6,z));
    }
    void terrain(){
        for(int j=0;j<=ny;j++)for(int i=0;i<=nx;i++){
            float x=left+i*dx,y=south+j*dx,z=shape(x,y,dry);
            V u={2*dx,0,shape(x+dx,y,dry)-shape(x-dx,y,dry)};
            V v={0,2*dx,shape(x,y+dx,dry)-shape(x,y-dx,dry)};
            int k=floor.put({x,y,z},unit(cross(u,v)),soil(x,y,z));
            if(i&&j)floor.quad(k-nx-2,k-nx-1,k,k-1,SOIL);
        }
        if(!dry){
            for(float y:{south,south+ny*dx})for(float x:{left,left+nx*dx})
                water.put({x,y,0},Z,rgb(0x37898b));
            water.quad(0,1,3,2,RIVER);
        }
    }
    float level(float x,float y)const{
        float u=(x-left)/dx,v=(y-south)/dx;
        int i=clamp(int(u),0,nx-1),j=clamp(int(v),0,ny-1);
        float a=sat(u-i),b=sat(v-j);
        auto at=[&](int x,int y){return floor.v[(j+y)*(nx+1)+i+x].p.z;};
        return (1-max(a,b))*at(0,0)+min(a,b)*at(1,1)+abs(a-b)*(a>b?at(1,0):at(0,1));
    }
    void woodland();
    void tree(int id,V p,float h,bool far);
    void palm(Mesh& m,V p,RNG& r,bool far);
    void branch(Mesh& m,V p,V direction,RNG& r,int kind,float L,float R,int depth,bool far);
    void blade(Mesh& m,V p,V aim,RNG& r,int kind,bool far);
    void meadow();
    void waste();
    void serpent();
};
