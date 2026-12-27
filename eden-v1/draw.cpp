#include "sun.hpp"
#include <chrono>
#include <sys/resource.h>
using Timer=chrono::steady_clock;
int main(int argc,char** argv){
    if(argc!=13)return 2;
    int mode=stoi(argv[1]),w=stoi(argv[2]),h=9*w/16,aa=stoi(argv[3]),frames=stoi(argv[4]);
    int probe=stoi(argv[5]);
    auto vec=[&](int j){return V{stof(argv[j]),stof(argv[j+1]),stof(argv[j+2])};};
    V eye=vec(6),look=vec(9);
    float mm=stof(argv[12]);
    V front=unit(look-eye),right=unit(cross(front,Z)),up=cross(right,front);
    auto begin=Timer::now();
    Frame world(mode);
    double setup=chrono::duration<double>(Timer::now()-begin).count();
    Info info;
    if(probe){
        if(!world.hit(eye,front,info))cout<<"-1 0\n";else cout<<info.mat<<" "<<info.dist<<"\n";
        return 0;
    }
    vector<unsigned char> bytes(w*h*3);
    const float xoff[]={.125,.625,.875,.375},yoff[]={.375,.125,.625,.875};
    for(int j=0;j<frames;j++){
        auto start=Timer::now();
        world.step(j);
        #pragma omp parallel for schedule(dynamic,3)
        for(int y=0;y<h;y++)for(int x=0;x<w;x++){
            V total;
            for(int a=0;a<aa;a++){
                float dx=aa==1?.5f:aa==2?.25f+a*.5f:xoff[a];
                float dy=aa==1?.5f:aa==2?.25f+a*.5f:yoff[a];
                V ray=front*mm+(right*(x+dx-w*.5f)+up*(h*.5f-y-dy))*(36.f/w);
                total+=world.sample(eye,unit(ray),a);
            }
            V c=total*(((mode==0?.683f:mode==1?.702f:.831f)-.34f*(sq(x/float(w)-.5f)+sq(y/float(h)-.5f)))/aa);
            int k=(y*w+x)*3;
            for(float a:{c.x,c.y,c.z}){
                float v=(a*(2.51f*a+.03f))/(a*(2.43f*a+.59f)+.14f);
                bytes[k++]=uint8_t(255*sqrtf(sat(v))+.5f);
            }
        }
        double sec=chrono::duration<double>(Timer::now()-start).count();
        fwrite(bytes.data(),1,bytes.size(),stdout);
        rusage ru{};getrusage(RUSAGE_SELF,&ru);
        cerr<<j<<" "<<setup<<" "<<sec<<" "<<ru.ru_maxrss<<"\n";
    }
}
