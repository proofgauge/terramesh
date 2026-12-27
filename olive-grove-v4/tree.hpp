#pragma once
#include "mesh.hpp"
#include <map>
#include <cassert>
using Links=vector<array<int,2>>;
struct Orchard {
    deque<Model> data;
    map<const Mesh*,Links> links;
    vector<Object> objects;
    V shadowCenter{0,6,1.8},offset{};
    float extent=37,span=11,wind=.537f,direction=.15f;
    bool field=true;
    void populate();
};
using Scene=Orchard;

const V brown=rgb(0x887560),bark=rgb(0x796f60);
void spray(Mesh& m,RNG r,bool far,float altitude,Links& joints){
    float yaw=r(-.28,.28);
    V a=unit(ray(yaw)+Z*altitude)*r(.35,.53);
    V green=mix(rgb(0x384b2d),rgb(0x667854),r());
    int count=far?6:9;
    vector<V> stem{V{}};
    for(int i=1;i<=count;i++){
        float t=float(i)/count;
        stem.push_back(a*t+Z*(.06f*sinf(pi*t)));
    }
    m.tube(stem,.007,.00147,brown,far?3:6);
    float phi=r.angle();
    for(int i=1;i<=count;i++){
        float yaw2=yaw+1.33f*sinf(phi+golden*i);
        V e=unit(ray(yaw2)+Z*(altitude*.44f+r(-.84,.32)));
        V end=e*r(.258,.411);
        V arc=r.disk(.034)+Z*r(.029,.084);
        int pairs=far?7:9+r.pick(4),sides=far?4:6;
        vector<V> shoots{stem[i]};
        for(int j=1;j<=pairs+1;j++){
            float t=float(j)/(pairs+1);
            shoots.push_back(stem[i]+end*t+arc*(4*t*(1-t)));
        }
        int first=m.v.size();
        m.tube(shoots,.00271,.00091,brown*.78f,sides);
        for(int j=1;j<=pairs;j++){
            V axial=unit(shoots[j+1]-shoots[j-1]);
            for(int k=0;k<2;k++){
                // Duplicate an actual vertex on the woody ring for a separate normal.
                int id=first+j*sides+(int(roundf(sides*j/4.f))+k*sides/2)%sides;
                V p=m.v[id].p,out=unit(p-shoots[j]);
                V dir=unit(axial*.758f+out*.88f+Z*r(-.25,.18));
                V side=unit(cross(Z,dir));
                side=unit(side+cross(dir,side)*r(-.92,.92));
                float L=r(.066,.098),W=L*r(.154,.192);
                if(far){L*=1.41;W*=2.37;}
                V c=green*(.88f+.041f*j)*r(.71,1.26);
                joints.push_back({int(m.v.size()),id});
                m.blade(p,dir*L,side,cross(dir,side)*r(-.003,.007),W,c,OLIVE,far?1:3,.19,.009,.77,r(-.23,.28));
                if(j==3 && k==0 && !far && r()<.36f){
                    V fruit=shoots[j]+out*.012f-Z*.026f;
                    m.stick(shoots[j],fruit,.00087,.00062,brown,4);
                    m.oval(fruit,Z*.013f,.0094,mix(rgb(0x352239),rgb(0xa09c42),r()),7,4);
                }
            }
        }
    }
}

struct Tree {
    Model& t;
    Mesh& m;
    RNG g;
    bool far;
    int stage;
    float radius;
    V top;
    Tree(Orchard& world,Model& tree,int stage):
      t(tree),m(t.part.front()),g{t.seed},far(t.lod>0),stage(stage),radius(stage==0?.102f:stage==1?.348f:.677f){
        for(int j=0;j<(far?5:9);j++){
            Mesh& part=t.part.emplace_back();
            spray(part,{hash32(t.seed+j+407)},far,-.72f+j*(far?.37f:.19f),world.links[&part]);
        }
        trunk();
        int n=stage==0?5:7;
        float ph=g.angle();
        for(int j=0;j<n;j++){
            float a=ph+j*golden+g(-.24,.24);
            V direction=ray(a);
            float reach=g(.98,1.91)*(stage==0?.71f:1);
            V p=top-Z*g(.055,.22);
            V q=p+direction*reach+Z*g(.45,1.24);
            if(j%4==0)q=p+direction*.57f+Z*g(1.43,1.97);
            float r=radius*g(.89,1.28)/sqrtf(n);
            V b=arm(p,q,r*1.55,r*.45,.198);
            fork(q,unit(q-p),.922f,r*.59f,far?2:3);
            V d=ray(a+1.64f),u=b+d*.751f+Z*g(.27,.83);
            arm(b,u,r*.56f,r*.19f,.086);
            fork(u,unit(d+Z*.68f),.686f,r*.39f,2);
        }
        float z=0;
        for(auto b:t.nodes)for(auto& v:t.part[b.mesh].v)z=max(z,b.base.z+v.p.z*b.scale);
        t.height=z;
    }
    V arm(V p,V q,float r0,float r1,float kink){
        int n=far?2:r0>.073?12:4;
        V bend=g.jitter(kink*len(q-p))-Z*(.059f*len(q-p));
        vector<V> path{p};
        for(int i=1;i<n;i++){
            float x=float(i)/n;
            path.push_back(mix(p,q,x)+bend*sinf(pi*x)+g.jitter(.032f*len(q-p)));
        }
        path.push_back(q);
        m.tube(path,r0,r1,bark*g(.81,1.14),far?4:r0>.073?22:5,r0>.055?.208:.045,g.angle(),BARK,.51f);
        return path[n/2];
    }
    void fork(V p,V d,float L,float radius,int depth){
        float ph=atan2f(d.y,d.x)+g(-.35,.35);
        for(int j=0;j<3;j++){
            float a=ph+(j==0?0:(j==1?1:-1)*g(.73,1.5));
            V v=unit(d*.54f+ray(a)+Z*(j?g(-.65,1.04):g(.33,1.27)));
            V q=p+v*(L*g(.73,1.38)*(stage?1:.772f));
            if(q.z<1.12f)q.z=p.z+.134f;
            V b=arm(p,q,max(radius*.73f,.007f),max(radius*.309f,.0041f),.133);
            if(depth>1)fork(q,v,L*.662,radius*.393f,depth-1);
            else{
                t.place(1+g.pick(t.part.size()-1),q,a,g(.95,1.041));
                V tip=b+ray(a+1.56f)*.215f+Z*.175f;
                arm(b,tip,.0081,.0043,.061);
                t.place(1+g.pick(t.part.size()-1),tip,a+1.56f,g(.958,1.043));
            }
        }
    }
    void trunk(){
        // Fluted shell. A window in the south face turns inwards into a lined cavity.
        int n=far?44:156,h=far?20:66;
        float height=stage==0?1.29f:1.55f;
        int width=stage==0?0:stage==1?int(n*.049):int(n*.102);
        int low=h/6,high=stage==1?h*11/20:h*4/5;
        vector<V> axes;
        float phase=g.angle();
        for(int i=0;i<=h;i++){
            float x=float(i)/h;
            V axis=ray(phase)*(.209f*x)+X*(.148f*sinf(4*x)*radius)+Z*(height*x-.098f);
            axes.push_back(axis);
            for(int j=0;j<n;j++){
                float z=(j-n/2.f)/n*tau;
                float a=z-1.571f+x*(.19f+.256f*stage)+.084f*sinf(5*z+6*x)-.148f*stage;
                float u=cosf(7*z+3*x)+.47f*sinf(11*z+5*x)+.264f*cosf(18*z-4*x);
                float crack=powf(.5f+.5f*cosf(37*z+3*sinf(6*z)+2*x),5);
                float r=radius*(1+.32f*powf(1-x,5)-.167f*x+.16f*sinf(9*x+1)*cosf(3*z)+
                    (.067f+.051f*stage)*u-.091f*crack);
                V c=bark*(.936f+.276f*u-.468f*crack)*g(.8,1.19);
                m.put(axis+ray(a)*r,ray(a),c);
            }
        }
        auto point=[&](int i,int j){return i*n+(j+n)%n;};
        for(int i=0;i<h;i++)for(int j=0;j<n;j++){
            if(i>=low&&i<high&&j>=n/2-width&&j<n/2+width)continue;
            m.quad(point(i,j),point(i,j+1),point(i+1,j+1),point(i+1,j),BARK);
            V u=m.v[point(i,j+1)].p-m.v[point(i,j-1)].p;
            V v=m.v[point(i+1,j)].p-m.v[point(max(i-1,0),j)].p;
            m.v[point(i,j)].n=unit(cross(u,v));
        }
        top=axes.back();
        int cap=m.put(top,Z,bark*.52f);
        for(int j=0;j<n;j++)m.tri(cap,point(h,j),point(h,j+1),BARK);
        if(width){
            vector<int> edge;
            int a=n/2-width,b=n/2+width;
            for(int j=a;j<b;j++)edge.push_back(point(low,j));
            for(int i=low;i<high;i++)edge.push_back(point(i,b));
            for(int j=b;j>a;j--)edge.push_back(point(high,j));
            for(int i=high;i>low;i--)edge.push_back(point(i,a));
            vector<int> prev=edge;
            V center=axes[(low+high)/2]+Y*(radius*.237f);
            for(int h=1;h<=8;h++){
                float t=h/8.f;
                vector<int> next;
                for(int ix:edge){
                    V p=m.v[ix].p;
                    V q=mix(p,center,t*.819f)+Y*(radius*.13f*sinf(pi*t));
                    q+=g.jitter(.018f*radius);
                    next.push_back(m.put(q,unit(center-q-Y*radius),brown*mix(.665f,.084f,t)));
                }
                for(size_t j=0;j<edge.size();j++){
                    size_t k=(j+1)%edge.size();
                    m.quad(prev[j],prev[k],next[k],next[j],BARK);
                }
                prev=next;
            }
            // The previous opening consumed 4*width plus two vertical sides per ring.
            // Keep the branch seed independent of changes in aperture width.
            if(stage==2)g.seed-=3*8*4*(width-int(n*.088));
            int end=m.put(center,-Y,brown*.047f);
            for(size_t j=0;j<edge.size();j++)m.tri(prev[j],prev[(j+1)%edge.size()],end,BARK);
        }
        for(int i=0;i<13;i++){
            float a=i*golden;
            if(stage==2 && sinf(a)<-.75f)a=cosf(a)<0?-2.51f:-.604f;
            vector<V> path;
            for(int j=0;j<=13;j++){
                float f=j/13.f;
                path.push_back(ray(a+.27f*sinf(5*f+a))*radius*(.39f+f*2.54f)
                   +Z*(radius*(powf(1-f,3)*g(.91,1.16)+.042f-.39f*f*f)));
            }
            m.tube(path,radius*.27,.007,bark*g(.72,1.18),far?5:14,.19,g.angle());
        }
    }
};
