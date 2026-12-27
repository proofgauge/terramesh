#pragma once
#include "mesh.hpp"

// Disturb one continuous cylindrical skin. Old scars share vertices with the bole.
struct Wound {int col,row; float rx,ry;};
vector<Wound> wounds(int n,int h,unsigned seed) {
    RNG q{hash32(seed+5731)};
    vector<Wound> holes;
    for(int i=0;i<6;i++)holes.push_back({int((i+.49f+q(-.109f,.109f))*n/6),
        int((.286f+.195f*(i%3)+q(-.049f,.049f))*h),n*q(.024f,.039f),h*q(.047f,.091f)});
    return holes;
}

void skin(Mesh& m,const vector<V>& path,int n,unsigned seed,bool olive,float rad,float old) {
    int h=path.size()-1;
    auto holes=wounds(n,h,seed);
    auto at=[&](int i,int j)->Vertex&{return m.v[clamp(i,0,h)*n+((j+n)%n)];};
    for(int i=0;i<=h;i++) for(int j=0;j<n;j++){
        auto& a=at(i,j);
        float u=j*tau/n,z=path[i].z;
        V out=unit(a.p-path[i]);
        float dr=0,shine=1;
        if(olive){
            // Longitudinal clefts remain aligned from row to row, with short offset end breaks.
            float meridian=32*j/float(n)+.115f*sinf(u*6+4*z)+.053f*sinf(13*z+u*9);
            int seam=int(roundf(meridian));
            float local=hash32(seed+unsigned(seam*172))*(1.f/4294967296.f);
            float w=meridian-floorf(meridian);
            float vertical=(z+.018f*sinf(5*u+z*3)) /(.116f+.115f*local)+local*10;
            float edge=min(w,1-w),cut=abs(vertical-roundf(vertical));
            float split=1-smooth(edge/.215f);
            float crosscut=(1-smooth(cut/.179f))*(.563f+.437f*local);
            float f=max(split,crosscut);
            dr=rad*(.038f*sinf(9*u+1.61f*z)+.019f*sinf(23*u+2*z)-.060f*f);
            shine=(1.217f-.86f*f)*(.81f+.27f*local);
            a.c=rgb(0x8c7f71);
        }else{
            float wave=z*8.35f+.095f*sinf(3*u+z*6)+.036f*sinf(11*u);
            float crease=abs(wave-roundf(wave));
            float rim=1-smooth(crease/.18f);
            dr=.0034f*rim-.0029f*(1-smooth(crease/.073f));
            shine=1-.243f*rim+.11f*smooth((.18f-abs(crease-.19f))/.094f);
        }
        for(auto& b:holes){
            float x=(j-b.col)/b.rx,y=(i-b.row)/b.ry;
            float r=sqrtf(x*x+y*y)*(olive?1.f:1.326f);
            if(r>1.72f)continue;
            r*=1+.041f*sinf(6*y+3*x)+.055f*sinf(4*x-y);
            float lip=1-smooth(abs(r-1.1f)/.392f);
            float inner=1-smooth((r-.26f)/.73f);
            if(olive) {
                dr+=min(.026f,rad*.069f)*lip-min(rad*.39f,.073f+.019f*old)*inner;
                shine*=(1+.4f*lip)*(1-.796f*inner);
            }else{
                dr+=.0086f*lip+.002f*inner;
                shine*=(1+.153f*lip)*(1-(.59f+.18f*cosf(r*9))*inner);
            }
        }
        a.p+=out*dr;
        a.c=a.c*shine;
    }
    for(int i=0;i<=h;i++)for(int j=0;j<n;j++){
        auto &q=at(i,j);
        V du=at(i,j+1).p-at(i,j-1).p,dv=at(i+1,j).p-at(i-1,j).p;
        q.n=unit(cross(du,dv));
    }
}
