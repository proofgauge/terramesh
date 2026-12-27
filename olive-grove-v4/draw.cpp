#include "grove.hpp"
#include "light.hpp"
#include <fstream>

template<class T> void emit(T a){fwrite(&a,sizeof(T),1,stdout);}
template<class T> void vec(const vector<T>& arr){emit(int(arr.size()));fwrite(arr.data(),sizeof(T),arr.size(),stdout);}
void dump(Orchard& world){
    emit(int(world.data.size()));
    for(auto& a:world.data){
        emit(a.age);emit(a.height);emit(a.lod);
        emit(int(a.part.size()));
        for(auto& m:a.part){
            vec(m.v);vec(m.f);vec(world.links[&m]);
        }
        vec(a.nodes);
    }
    emit(int(world.objects.size()));
    for(auto& b:world.objects){
        for(int i=0;i<int(world.data.size());i++)if(&world.data[i]==b.m)emit(i);
        emit(b.at);emit(b.yaw);
    }
}

int main(int argc,char** argv){
    Scene scene;
    scene.populate();
    if(argc==1){dump(scene);return 0;}
    if(argc!=14)return 2;
    int w=stoi(argv[2]),h=stoi(argv[3]),ss=stoi(argv[4]),shadow=stoi(argv[5]),frames=stoi(argv[6]);
    auto point=[&](int k){return V{stof(argv[k]),stof(argv[k+1]),stof(argv[k+2])};};
    V eye=point(7),target=point(10);
    scene.span=stof(argv[13]);
    if(scene.span<4){
        scene.extent=13;scene.shadowCenter=target;
    }
    Camera cam(eye,target,scene.span,w*ss,h*ss);
    Studio studio(scene,cam,Lighting(argv[1]),shadow,false);
    auto start=Clock::now();
    vector<uint8_t> bytes;
    for(int k=0;k<frames;k++){
        studio.draw(k/24.f,ss,bytes);
        fwrite(bytes.data(),1,bytes.size(),stdout);
        if(k==0){
            vector<uint8_t> mask(w*h);
            auto& frame=studio.view;
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){
                int i=(ss*y+ss/2)*w*ss+ss*x+ss/2;
                if(frame.z[i]>=faraway)continue;
                auto& px=frame.surface[i];
                if(px.mat==BARK)mask[y*w+x]=1;
                if(px.mat==OLIVE)mask[y*w+x]=dot(px.n,cam.view(x*ss+.5f,y*ss+.5f))>0?3:2;
            }
            fwrite(mask.data(),1,mask.size(),stdout);
        }
        if(k%12==0 || k==frames-1)cerr<<k<<" "<<elapsed(start)<<endl;
    }
}
