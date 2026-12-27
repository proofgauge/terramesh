// Emit contiguous buffer blocks and bounds for the Python glTF writer.
#include "plant.hpp"
#include <limits>
#include <type_traits>
template<class T> void one(T a){fwrite(&a,sizeof(T),1,stdout);}
template<class T> void many(const vector<T>& v){fwrite(v.data(),sizeof(T),v.size(),stdout);}
using RGBA=array<uint8_t,4>;
RGBA color(V c){
    auto ch=[](float t){return uint8_t(nearbyintf(255*sat(t)));};
    return {ch(c.x),ch(c.y),ch(c.z),255};
}
void bounded(const vector<V>& v){
    V lo=v[0],hi=v[0];
    for(auto p:v){
        lo={min(lo.x,p.x),min(lo.y,p.y),min(lo.z,p.z)};
        hi={max(hi.x,p.x),max(hi.y,p.y),max(hi.z,p.z)};
    }
    one(lo);one(hi);many(v);
}
template<class Index>void mesh(const Model& a,int j,const Wind& wind,bool animated){
    const auto& part=a.part[j];
    int n=int(part.v.size());
    array<vector<Index>,10> idx;
    for(auto q:part.f){
        auto &items=idx[q.mat];
        items.push_back(q.a);items.push_back(q.b);items.push_back(q.c);
        if(q.mat==OLIVE){
            idx[9].push_back(q.c);idx[9].push_back(q.b);idx[9].push_back(q.a);
        }
    }
    vector<V> p(n),norm(n);
    vector<RGBA> col(n);
    array<vector<V>,6> motion;
    if(animated)for(auto& v:motion)v.resize(n);
    for(int k=0;k<n;k++){
        auto &v=part.v[k];
        p[k]=v.p*a.scale;
        norm[k]=v.n;
        col[k]=color(v.c);
        if(animated){
            Wave wave=wind.at(p[k],v.flex*a.scale,j);
            for(int i=0;i<6;i++)motion[i][k]=wave.d[i];
        }
    }
    bounded(p);many(norm);many(col);
    if(animated)for(auto& v:motion)bounded(v);
    for(int k=0;k<10;k++){
        auto& block=idx[k];
        one(uint32_t(block.size()));
        if(!block.size())continue;
        if(k==9){
            for(int t=0;t<n;t++){
                norm[t]=-norm[t];
                col[t]=color(part.v[t].c*V{1.19f,1.13f,1.22f}+V{.167f,.189f,.21f});
            }
            many(norm);many(col);
        }
        many(block);
    }
}
array<float,6> key(int i){
    const double a=2*acos(-1.)*(i%96)/96.;
    return {float(sin(a)),float(cos(a)),float(sin(3*a)),float(cos(3*a)),float(sin(9*a)),float(cos(9*a))};
}
int main(int argc,char** argv){
    if(argc!=11)return 1;
    static_assert(sizeof(V)==12 && sizeof(Instance)==24 && sizeof(float)==4);
    Model a=build(argv[1],stof(argv[2]),stof(argv[3]),argv[4],stoul(argv[5]),stoi(argv[6]));
    float speed=stof(argv[7]),angle=stof(argv[10]);
    Wind wind(a,speed,{stof(argv[8]),stof(argv[9]),0},angle);
    bool lean=a.name=="wheat" || a.name=="dry_grass" || a.name=="reed" || a.name=="spring_grass";
    vector<bool> used(a.part.size());
    for(auto& n:a.nodes)used[n.mesh]=true;
    one(int(a.part.size()));one(int(a.nodes.size()));one(a.scale);
    for(int j=0;j<int(a.part.size());j++){
        int n=int(a.part[j].v.size());
        if(!used[j]||!a.part[j].f.size())n=0;
        one(n);
        if(n>=65535)mesh<uint32_t>(a,j,wind,speed>0);
        else if(n>0)mesh<uint16_t>(a,j,wind,speed>0);
    }
    if(speed>0)for(int k=0;k<=96;k++)one(key(k));
    for(auto n:a.nodes){
        n.base=n.base*a.scale;
        if(n.mesh && (a.name=="wheat" || a.name=="reed"))n.yaw+=angle;
        one(n);
        if(speed==0)continue;
        Wave w=wind.root(n.base);
        bool translate=n.mesh && dot(w.d[0],w.d[0])>0;
        bool rotate=n.mesh && lean;
        one(int(translate));one(int(rotate));
        if(translate)for(int i=0;i<=96;i++)one(n.base+w.value(key(i)));
        if(rotate)for(int i=0;i<=96;i++){
            float t=.5f*wind.lean(n.base,(i%96)/24.f),s=sinf(t),c=cosf(t);
            float y=n.yaw*.5f;
            one(array<float,4>{s*sinf(y-angle),s*cosf(y-angle),c*sinf(y),c*cosf(y)});
        }
    }
    return ferror(stdout)?1:0;
}
