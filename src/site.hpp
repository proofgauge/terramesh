#pragma once
#include "field.hpp"

struct View{V o,at;float fov;};
struct Grove{Mesh tree[3];} plants;

struct Site:Field{
    Mesh solid,moving,water;
    View cam;
    float waterRange;
    Site(Request r):Field(r){layout();}
    void bush(int j,V o,float h,float a){
        auto &m=plants.tree[j];
        int base=solid.v.size();
        float co=cosf(a),si=sinf(a);
        auto rot=[&](V v){return V{v.x*co-v.y*si,v.x*si+v.y*co,v.z};};
        for(auto &v:m.v)solid.put(o+rot(v.p)*h,rot(v.n),v.c);
        for(auto &f:m.f)solid.tri(f.a+base,f.b+base,f.c+base,f.mat);
    }
    void rock(V o,float size,RNG &g,V tint){
        V axes={size,size*g(.58f,1.f),size*g(.25f,.65f)};
        float j=g.angle();
        patch(solid,10,6,Stone,[&](float u,float v){
            float a=u*tau,b=(v-.5f)*3.14f;
            V d=ray(a)*cosf(b)+Z*sinf(b);
            float k=1+.14f*sinf(6*d.x+j)*cosf(8*d.y-j)+.071f*cosf(7*a+j)*cosf(b);
            return Vertex{o+d*axes*k,{},tint*(.86f+.17f*d.z+.093f*sinf(a*7)),0};
        });
    }
    void layout(){
        RNG g{unsigned(r.seed*987+613)};
        auto ground=[&](V o,V d,int nx,int ny,int kind){
            patch(solid,nx,ny,kind,[&](float u,float v){
                float x=o.x+d.x*u,y=o.y+d.y*v;
                return Vertex{{x,y,bed(x,y)},{},white,0};
            });
        };
        if(r.kind==River||r.kind==Wade){
            float w=r.width;
            cam=r.kind==Wade?View{{1.32f,-2.41f,.971f},{0,0,.292f},42}:
                View{{-4,-.5f*w-1.3f,2.86f},{3.74f,-.21f*w,1.345f},66};
            if(r.close)cam=r.kind==Wade?View{{1.115f,-1.34f,.783f},{.132f,0,.372f},38}:
                View{{-1.77f,-.5f*w+2.79f,1.44f},{.23f,bank(0,-1)+.45f,.082f},58};
            for(int side:{-1,1}){
                patch(solid,611,137,Clay,[&](float u,float v){
                    float x=-21+89*u,y=bank(x,side)+side*(-min(.5f*w,4.f)+v*12);
                    return Vertex{{x,y,bed(x,y)},{},white,0};
                });
                for(int i=0;i<18;i++){
                    float x=g(-12,63);
                    float y=bank(x,side)+side*g(1.5f,3.5f);
                    if(side<0&&x<5)continue;
                    int n=i%4==0?0:1;
                    bush(n,{x,y,bed(x,y)-.32f},n?g(4.07f,7.62f):g(8.f,12.6f),g.angle());
                }
                for(int i=0;i<111;i++){
                    float x=g(-10,39),y=bank(x,side)+side*g(-.34f,.96f);
                    if(side<0&&x<3&&x>-6&&r.kind==River)continue;
                    if(cosf(.71f*x)<-.46f)continue;
                    bush(2,{x,y,bed(x,y)-.093f},g(.51f,1.81f),g.angle());
                }
                for(int i=0;i<155;i++){
                    float x=g(-7,23),y=bank(x,side)+side*g(-.81f,1.07f);
                    rock({x,y,bed(x,y)-.023f},g(.035f,.322f),g,rgb(0x97805c)*g(.51f,1.3f));
                }
            }
            if(r.kind==River){
                for(int i=0;i<11;i++){
                    float x=g(10.f,54.f),y=bank(x,1)+g(1.3f,4.1f);
                    bush(1,{x,y,bed(x,y)-.16f},g(3.6f,8.f),g.angle());
                }
                for(float x:{-.84f,.956f,1.48f,4.21f,6.73f}){
                    float y=bank(x,-1)+.077f;
                    bush(2,{x,y,bed(x,y)-.06f},g(.42f,1.14f),g.angle());
                }
            }
        }else if(r.kind==Sea){
            cam=r.close?View{{.68f,-4.16f,1.27f},{0,-1.66f,0},52}:
                  View{{2.44f,-6.41f,1.63f},{-.37f,.81f,.38f},71};
            patch(solid,441,218,Sand,[&](float u,float v){
                float x=-25+50*u,y=-11-.36f*x+v*24;
                return Vertex{{x,y,bed(x,y)},{},white,0};
            });
            for(int i=0;i<216;i++){
                float x=g(-5.4f,6),y=g(-6.4f,-.61f);
                rock({x,y,bed(x,y)-.003f},g(.006f,.052f),g,
                     rgb(i%4==0?0xded1b2:0x766758)*g(.43f,1.f));
            }
        }else if(r.kind==Lake){
            cam=r.close?View{{-1.4f,-3.63f,.94f},{-.36f,-2.002f,.01f},56}:
                View{{0,-4.54f,1.32f},{.16f,4.97f,.724f},69};
            ground({-16,-6},{32,16},199,119,Sand);
            for(int i=0;i<68;i++){
                float x=g(-4,4),y=g(-3.95f,-1.72f);
                if(abs(x)<1.17f&&y>-3.34f)continue;
                rock({x,y,bed(x,y)},g(.14f,.61f),g,rgb(0x635e58)*g(.5,1.35));
            }
            for(int i=0;i<11;i++){
                float x=g(-3.64f,-1.11f),y=g(-2.56f,-1.11f);
                bush(2,{x,y,bed(x,y)-.06f},g(.97,1.63),g.angle());
            }
        }else if(r.kind==Rain){
            cam=r.close?View{{.2f,-1.12f,.528f},{0,-.256f,0},58}:
              View{{-.46f,-3.07f,1.04f},{.315f,1.36f,.373f},62};
            ground({-6,-4},{12,13},450,498,Floor);
            for(int i=0;i<11;i++){
                float x=g(-17,17),y=g(9.6,25);
                bush(i%3==0?0:1,{x,y,-.83},g(3.6,8.8),g.angle());
            }
            for(int i=0;i<54;i++){
                float x=g(-11,11),y=g(6.94,9.21);
                rock({x,y,-.02f},g(.21,.94),g,rgb(0x777470));
            }
        }else{
            float h=radius;
            cam=r.close?View{{.36f*h,-1.78f*h,1.69f*h},{.08f*h,.18f*h,0},48}:
                View{{1.08f*h,-3.46f*h,2.82f*h},{0,0,-.134f*h},51};
            auto turn=[&](vector<V> shape,V tint){
                for(int i=1;i<int(shape.size());i++){
                    V a=shape[i-1],b=shape[i];
                    patch(solid,144,4,Pot,[&](float u,float v){
                        float az=tau*u;V q=mix(a,b,v);
                        float ring=q.x*h*(1+.0028f*sinf(5*az)+.0037f*sinf(az*2+.9f));
                        float z=q.y*h+.0012f*h*sinf(az*3);
                        return Vertex{ray(az)*ring+Z*z,{},tint,q.y};
                    });
                }
            };
            if(r.style==0)turn({{.002f,-.73f},{.47f,-.73f},{.47f,-.673f},{.739f,-.52f},{.91f,-.287f},{1.04f,-.038f},{1.09f,.136f},{1.102f,.169f},{1.078f,.192f},{1.042f,.194f},{1.017f,.173f},{1,0},{.89f,-.231f},{.703f,-.432f},{.44f,-.571f},{.002f,-.59f}},rgb(0xb66439));
            if(r.style==1)turn({{.002f,-2.68f},{.79f,-2.68f},{1.54f,-1.86f},{1.59f,-1.21f},{1.46f,-.78f},{1.097f,-.31f},{1.093f,.071f},{1.245f,.119f},{1.25f,.23f},{1.186f,.281f},{1.051f,.289f},{.98f,.211f},{1,0},{1.032f,-.31f},{1.39f,-.96f},{1.38f,-1.6f},{.51f,-2.47f},{.002f,-2.47f}},rgb(0x9e5a31));
            if(r.style==2)turn({{.001f,-1.54f},{.75f,-1.54f},{.81f,-1.46f},{.76f,-1.32f},{1.08f,.192f},{1.06f,.238f},{1.012f,.235f},{1,0},{.746f,-1.186f},{.62f,-1.35f},{.002f,-1.35f}},rgb(0xc6aa82));
            float floorZ=-h*(r.style==0?.73f:r.style==1?2.68f:1.54f);
            patch(solid,8,8,Stone,[&](float u,float v){return Vertex{{(u-.5f)*19*h,(v-.5f)*19*h,floorZ},{},rgb(0x91826b),0};});
        }
    }
    void actor(float t){
        auto &m=moving;
        float q=rise(t),z=.51f-.534f*(1-q);
        V skin=rgb(0x9d9c96),tee=rgb(0x909a96);
        auto ball=[&](V p,V axes,V col){
            patch(m,48,28,Body,[&](float u,float v){
                float a=u*tau,b=(v-.5f)*pi;
                V e=(ray(a)*cosf(b)+Z*sinf(b))*axes;
                return Vertex{p+e,{},col,0};
            });
        };
        float lean=.123f*(1-q);
        ball({0,lean+.011f,z+.181f},{.091f,.111f,.135f},skin);
        ball({0,lean+.043f,z+.121f},{.081f,.092f,.083f},skin);
        m.tube({{0,0,z-.065f},{0,lean,z+.14f}},.084f,.067f,skin,22,.0f,0,Body);
        patch(m,93,48,Fabric,[&](float u,float v){
            float a=u*tau,w=.179f+.061f*smooth(v*1.64f)-.158f*smooth((v-.863f)/.137f);
            float d=.116f+.025f*sinf(v*2.81f)-.071f*smooth((v-.878f)/.122f);
            float fold=1+.032f*sinf(13*a+2.1f*v)+.022f*cosf(21*a-3*v)+.024f*cosf(6*a+12*v);
            V p={w*cosf(a)*fold,d*sinf(a)*fold+lean*v,z-.64f+v*.684f};
            float edge=z+.021f+.024f*cosf(5*a+.8f)+.016f*sinf(19*a);
            float wet=smooth((edge-p.z-.12f*q+.03f*sinf(a*13))*41.f);
            return Vertex{p,{},tee*(1-.62f*wet)*(.87f+.13f*cosf(a*16+3*v)),wet};
        });
        for(float side:{-1.f,1.f}){
            ball({.084f*side,lean+.003f,z+.165f},{.018f,.023f,.039f},skin);
            V shoulder={.183f*side,lean,z-.047f};
            V elbow={side*(.334f+.042f*(1-q)),-.042f-.101f*(1-q),z-.275f};
            V wrist={side*.342f,.102f,z-.451f+.066f*(1-q)};
            ball(shoulder,{.089f,.112f,.082f},tee*.79f);
            m.tube({shoulder,mix(shoulder,elbow,.34f),elbow},.075f,.048f,skin,24,0,0,Body);
            ball(elbow,{.048f,.05f,.049f},skin);
            m.tube({elbow,mix(elbow,wrist,.36f),wrist},.049f,.028f,skin,24,0,0,Body);
            ball(wrist+V{0,.037f,-.044f},{.032f,.049f,.073f},skin);
            for(int j=0;j<2;j++){
                V root=j?elbow+V{.011f*side,-.041f,-.017f}:shoulder+V{.047f*side,-.107f,-.011f};
                RNG g{unsigned((side+2)*3457+1123*j)};
                for(int i=0;i<73;i++){
                    float release=g(j?1.22f:.88f,3.59f),a=t-release;
                    float dz=.534f*(q-rise(release));
                    V velocity={g(.035f,.29f)*side,g(-.15f,.041f),g(-.03f,.192f)};
                    V p=root+g.jitter(.026f)+velocity*a-Z*(4.905f*a*a+dz);
                    float size=g(.0018f,.0046f);
                    if(a<0||p.z<0)continue;
                    m.oval(p,Z*(size*(1.3f+5.1f*a)),size,white,8,5,Drop);
                }
            }
        }
    }
    void update(float t){
        moving.v.clear();moving.f.clear();
        if(r.kind==Wade)actor(t);
        if(r.kind==River){
            for(int i=0;i<4;i++){
                float x=(i==0?-1.61f:i==1?3.41f:i==2?7.63f:2.91f)+t*r.speed*.83f;
                float y=bank(x,-1)+min(r.width*.61f,(i==0?1.67f:i==1?6.89f:i==2?5.82f:12.11f));
                float a=2.162f*i+.17f*sinf(t*1.15f);
                V p={x,y,eval(x,y,t).z+.021f};
                V d=ray(a)*(i==1?.843f:i==0?.43f:.264f);
                V col=rgb(0x61412a);
                moving.tube({p-d,p-d*.55f+Z*.049f,p,p+d*.48f+Z*.024f,p+d},.061f,.026f,col,13,.18f,0,Float);
                moving.tube({p,p+d*.18f+Z*.086f,p+d*.21f+Z*.163f+V{0,.131f,0}},.026f,.008f,col,9,.11f,0,Float);
            }
        }
    }
};
