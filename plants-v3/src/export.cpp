#include "plant.hpp"
template<typename T> void write(const T& v){fwrite(&v,sizeof(T),1,stdout);}
int main(int argc,char** argv){
    if(argc!=11)return 1;
    auto a=build(argv[1],stof(argv[2]),stof(argv[3]),argv[4],stoul(argv[5]),stoi(argv[6]));
    Wind wind(a,stof(argv[7]),{stof(argv[8]),stof(argv[9]),0},stof(argv[10]));
    write(int(a.part.size()));write(int(a.nodes.size()));write(a.scale);
    for(int i=0;i<int(a.part.size());i++){
        Mesh& m=a.part[i];
        write(int(m.v.size()));write(int(m.f.size()));
        // Write vertices in blocks, avoiding two stdio calls per point.
        struct Record {Vertex v; Wave w;};
        static_assert(sizeof(Record)==112);
        Record records[256];
        for(size_t k=0;k<m.v.size();k+=256){
            size_t n=min(m.v.size()-k,size_t(256));
            for(size_t j=0;j<n;j++){
                Vertex v=m.v[k+j];
                v.p=v.p*a.scale;
                records[j]={v,wind.at(v.p,v.flex*a.scale,i)};
            }
            fwrite(records,sizeof(Record),n,stdout);
        }
        fwrite(m.f.data(),sizeof(Face),m.f.size(),stdout);
    }
    for(auto n:a.nodes){
        n.base=n.base*a.scale;
        if(n.mesh && (a.name=="reed" || a.name=="wheat"))n.yaw+=stof(argv[10]);
        write(n);write(wind.root(n.base));
    }
    return ferror(stdout)?1:0;
}
