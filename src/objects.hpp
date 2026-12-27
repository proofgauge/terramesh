#pragma once
#include "shape.hpp"
enum Source{Lamp,Stand,Candle,Torch,Coal,Fire,Incense,Dust};
struct Camera{V eye,at;float span;};
struct Request{int kind,seed,view,w,h,aa,threads;float height,wind;};
struct Maker{
    Request r;
    Mesh m,carried;
    V root,light;
    RNG g;
    Camera shot;
    float size;
    int kind;
    bool lamp()const{return kind<=Candle;}
    V amber=rgb(0xbb6741),bronze=rgb(0xb38449),iron=rgb(0x43352d),ivory=rgb(0xffe7ad);
    Maker(Request q):r(q),g{unsigned(q.seed+1183)},size(q.height),kind(q.kind){
        room();
        if(kind<=Stand)lampstand();
        if(kind==Candle)candle();
        if(kind==Torch){
            if(r.view!=1)swap(m,carried);
            torch();
            if(r.view!=1)swap(m,carried);
        }
        if(kind==Coal||kind==Fire)brazier();
        if(kind==Incense)incense();
        if(kind==Dust){root={-.66f,.61f,1.12f};light=root;shot={{.19f,-1.223f,.565f},{-.173f,.23f,.623f},1.07f};}
        if(r.view==1)shot={{.495f,-2.85f,1.073f},{0,.064f,.494f},3.279f};
        if(r.view==2&&kind!=Dust){
            V look=root+Z*(size*(lamp()?.39f:.36f));
            shot={look+V{.64f,-1.64f,.47f}*size,look,2.47f*size};
        }
    }
    // Piecewise lathe. The profile goes up the exterior, over the rim, then inside.
    void spin(V o,vector<pair<float,float>> rz,V c,int mat,int n=64,float ripple=.009f){
        patch(m,n,int(rz.size())-1,mat,[&](float u,float v){
            auto [radius,z]=rz[lround(v*(rz.size()-1))];
            float a=u*tau;
            float w=ripple*(sinf(3*a+9*z)+.39f*sinf(7*a+24*z)+.27f*cosf(17*a+72*z));
            return Vertex{o+ray(a)*(radius*(1+w))+Z*(z+radius*w*.22f*smooth(z*61)),{},c*(1+.037f*cosf(15*v)),0};
        });
    }
    void arc(V o,V x,V y,float a,float b,float rad,V c,int mat,int steps=40){
        vector<V> q;
        for(int j=0;j<=steps;j++){float t=mix(a,b,float(j)/steps);q.push_back(o+x*cosf(t)+y*sinf(t));}
        m.tube(q,rad,rad,c,10,.043f,1,mat);
    }
    void jar(V o,float h,V col){
        auto s=[&](float x){return x*h;};
        spin(o,{{.001f,0},{s(.199f),0},{s(.202f),s(.07f)},{s(.3f),s(.27f)},{s(.33f),s(.43f)},
             {s(.315f),s(.54f)},{s(.28f),s(.61f)},{s(.216f),s(.697f)},{s(.126f),s(.753f)},
             {s(.109f),s(.853f)},{s(.121f),s(.944f)},{s(.143f),s(.955f)},{s(.141f),h},
             {s(.091f),h},{s(.083f),s(.95f)},{s(.1f),s(.747f)},{.001f,s(.65f)}},col,Clay);
        arc(o+V{s(.223f),0,s(.693f)},X*s(.176f),Z*s(.196f),-1.29f,2.25f,s(.034f),col,Clay);
        for(float z:{.402f,.462f,.506f}){
            float radius=s(z<.46f?.329f:z<.5f?.328f:.322f);
            arc(o+Z*s(z),X*radius,Y*radius,0,tau,s(.007f),col*.382f,Clay);
        }
    }
    void room(){
        RNG b{187};
        plank(m,{0,0,-.572f},{5,6,.12f},rgb(0x837463),Floor);
        for(float side:{-1.f,1.f}){
            plank(m,{side*1.55f,-.58f,.824f},{.22f,3.1f,3.f},rgb(0xa6927a),Stone);
        }
        // Dressed limestone courses, with an unglazed opening to the left.
        for(int j=0;j<14;j++){
            float z=-.41f+j*.214f;
            auto wall=[&](float l,float r){
                plank(m,{(r+l)*.5f,.928f,z},{r-l,.132f,.215f},rgb(0x796e5f),Plaster);
                int n=max(1,int(round((r-l)/.367f)));
                float x=l;
                for(int i=0;i<n;i++){
                    float x2=i+1==n?r:mix(l,r,(i+1+b(-.33f,.31f))/n);
                    plank(m,{(x+x2)*.5f,.816f+b(-.016f,.012f),z+b(-.002f,.002f)},
                           {x2-x-b(.006f,.013f),.142f,b(.201f,.212f)},rgb(0xb9a389)*b(.657f,1.06f),Stone);
                    x=x2;
                }
            };
            if(j>=5&&j<9){wall(-1.63f,-.984f);wall(-.524f,1.63f);}
            else wall(-1.63f,1.63f);
        }
        plank(m,{-.754f,1.08f,.98f},{.932f,.06f,1.51f},white,Window);
        plank(m,{-.754f,.726f,.531f},{.591f,.352f,.068f},rgb(0x927e68));
        for(int i=-1;i<=1;i++)
            plank(m,{-.754f+.124f*i,.804f,.974f},{.019f,.042f,.857f},rgb(0x382a1e),Timber);
        plank(m,{-.754f,.779f,1.045f},{.472f,.046f,.027f},rgb(0x443127),Timber);
        plank(m,{0,.043f,-.042f},{1.73f,1.046f,.084f},rgb(0xbc9d75));
        for(int j=0;j<2;j++)for(int i=-1;i<=1;i++){
            plank(m,{i*.517f,.047f,-.192f-.216f*j},{.51f,.946f,.208f},rgb(0x9a8366)*b(.71f,1.07f));
        }
        jar({.616f,.285f,0},.43f,rgb(0x9e5737));
        jar({.49f,.043f,0},.214f,rgb(0xa57958));
        jar({-.586f,.32f,0},.307f,rgb(0x825036));
        spin({-.498f,-.163f,0},{{0,0},{.044f,0},{.081f,.038f},{.094f,.082f},{.094f,.089f},
             {.086f,.088f},{.072f,.043f},{.031f,.012f},{0,.012f}},rgb(0x9c6142),Clay);
        for(int j=0;j<180;j++){
            V q=b.disk(.46f);q.z=.00039f;
            m.oval(q,ray(b.angle())*b(.00035f,.003f),b(.00036f,.00081f),rgb(0x534539),5,3,Stone);
        }
    }
    void wick(V p){
        V d={.0018f,.00031f,.0046f};
        m.tube({p-Z*.003f,p,p+d*.51f,p+d},.00179f,.00092f,rgb(0x36261d),15,.138f,2,Wick);
        for(int j=0;j<9;j++){
            V a=ray(j*golden)*.00079f;
            m.stick(p+d*.4f+a,p+d+a+g.jitter(.00033f),.00038f,.00025f,white,6,Redtip);
        }
        m.oval(p+d,Z*.00082f,.0009f,white,9,6,Redtip);
        root=p+V{.00087f,0,.00121f};light=root+Z*(size*.43f);
    }
    void lampstand(){
        V o={-.029f,0,0};
        if(kind==Stand){
            spin(o,{{0,0},{.124f,0},{.128f,.011f},{.109f,.021f},{.094f,.024f},{.093f,.032f},{.049f,.051f},
                  {.038f,.065f},{.043f,.081f},{.04f,.095f},{.021f,.115f},{.016f,.526f},{.023f,.566f},
                  {.041f,.594f},{.034f,.617f},{.091f,.65f},{.101f,.669f},{.104f,.676f},{.093f,.678f},
                  {.08f,.659f},{.001f,.656f}},bronze,Metal,70);
            for(float z:{.104f,.126f,.529f,.541f,.567f,.582f})
                m.stick(o+Z*z,o+Z*(z+.0067f),.032f,.031f,bronze,44,Gold);
            o+=Z*.657f;
        }
        vector<pair<float,float>> p={{0,0},{.026f,0},{.027f,.003f},{.03f,.004f},{.038f,.011f},{.042f,.019f},
          {.042f,.022f},{.04f,.026f},{.035f,.03f},{.03f,.032f},{.027f,.0327f},{.025f,.031f},{.023f,.0318f},
          {.021f,.0306f},{.019f,.028f},{.014f,.024f},{.0113f,.024f},{.0111f,.022f},{.014f,.02f},{.027f,.013f},{.02f,.005f},{0,.005f}};
        patch(m,120,p.size()-1,Clay,[&](float u,float v){
            float a=u*tau;int j=lround(v*(p.size()-1));auto [d,z]=p[j];
            float snout=powf(sat(cosf(a)),14.f)*smooth((d-.022f)*68);
            V loc=o+ray(a)*(d*(1+.009f*sinf(3*a)+.0037f*cosf(17*a)));
            loc+=X*(.028f*snout);loc.z+=z+snout*.0031f+.00022f*cosf(8*a);
            V shade=amber*(j==5?.667f:j==10||j==12?.56f:j>=17?.25f:1.f);
            return Vertex{loc,{},shade*(1-.66f*snout),0};
        });
        for(int j=2;j<=22;j++){
            float a=tau*j/24;
            V at=o+ray(a)*.033f+Z*.03099f;
            m.oval(at,ray(a)*.0031f,.00161f,amber,9,6,Clay);
        }
        m.stick(o+Z*.018f,o+Z*.019f,.019f,.019f,rgb(0x47230c),47,Oil);
        arc(o+V{-.045f,0,.029f},X*.013f,Z*.014f,.026f,4.91f,.0047f,amber,Clay);
        V lip=o+V{.0547f,0,.0311f};
        spin(lip,{{.009f,-.006f},{.0096f,-.001f},{.008f,.0017f},{.0053f,.0013f},{.0051f,-.003f}},
            amber*.381f,Clay,39,.041f);
        m.stick(lip-Z*.0031f,lip+Z*.00126f,.0056f,.0053f,rgb(0x221715),26,Oil);
        wick(lip+Z*.00161f);
        shot={o+V{.105f,-.218f,.154f},o+V{.008f,0,.026f},.196f};
        if(kind==Stand)shot={{.329f,-1.28f,.85f},{-.02f,0,.363f},1.42f};
    }
    void candle(){
        spin({},{{0,0},{.054f,0},{.058f,.005f},{.052f,.01f},{.043f,.011f},{.026f,.015f},{.024f,.035f},
            {.022f,.037f},{.019f,.036f},{.017f,.018f}},bronze,Metal);
        V o=Z*.154f;
        patch(m,90,22,Wax,[&](float u,float v){
            float a=tau*u,t=smooth((v-.81f)*6);
            float radius=.0178f*(1+.017f*sinf(5*a+3*v))*(1-t*.95f);
            float z=.022f+.139f*min(.96f,v*1.197f)-.0039f*t;
            z+=sq(v)*(.0029f*cosf(3*a)-.0016f*sinf(7*a))*(1-t);
            return Vertex{ray(a)*radius+Z*z,{},ivory,0};
        });
        for(int j=0;j<10;j++){
            V d=ray(g.angle());
            V a=o+d*.0164f,b=a-Z*g(.017f,.086f);
            m.tube({a-Z*.006f,a+d*.001f,mix(a,b,.44f)+d*.0011f,b},.0029f,.0018f,ivory,10,.08f,j,Wax);
            m.oval(b,Z*.0037f,.00239f,ivory,8,6,Wax);
        }
        wick(o);shot={{.064f,-.398f,.219f},Z*.094f,.418f};
    }
    void torch(){
        root=Z*.893f;light=root+Z*(size*.319f);
        V p=V{-.094f,0,-.012f},u=unit(root-p);
        m.stick(p,root,.021f,.032f,rgb(0x62371e),18,Timber);
        for(int j=0;j<41;j++){
            V a=ray(j*golden);
            V q=root+a*g(.019f,.05f);
            m.tube({root-u*.218f+a*.018f,q-u*.112f,q+u*g(-.033f,.029f)},.007f,.0109f,
                rgb(0x5c3b22)*g(.52f,1.13f),8,.179f,j,Bark);
        }
        for(int j=0;j<17;j++){
            float z=.191f-j*.0105f;
            float rad=.035f+.026f*smooth((.224f-z)*5.21f);
            arc(root-u*z, X*rad,Y*rad,j*.41f,tau+j*.41f,.00791f,
                j>=14?rgb(0x261811):rgb(0x806044)*g(.64f,1.14f),Flax,44);
        }
        for(int j=0;j<46;j++){
            V p=root+g.disk(.048f)-u*g(0,.024f);
            m.oval(p,u*g(.012f,.035f),.0082f,rgb(0x2c1b14),7,4,Ember);
        }
        shot={{.179f,-1.18f,1.19f},root+Z*.103f,1.302f};
    }
    void lump(V o,V extent,V color,int mat,float seed){
        // Chipped angular chunks. Independent radical scales prevent round briquettes.
        int n=6+g.pick(4);V axis=ray(seed),back=cross(Z,axis);
        vector<V> points;
        for(int j=0;j<n;j++){
            float a=tau*(j+g(-.209f,.209f))/n;
            points.push_back(V{cosf(a)*g(.74f,1.11f),sinf(a)*g(.76f,1.12f),0});
        }
        auto face=[&](V a,V b,V c){
            int k=m.v.size();V dir=unit(cross(b-a,c-a));
            for(V v:{a,b,c})m.put(v,dir,color,seed);m.tri(k,k+1,k+2,mat);
        };
        vector<V> verts;
        for(int j=0;j<4;j++)for(V q:points){
            V v=q*extent;
            verts.push_back(o+(axis*v.x+back*v.y)*(j==0?.59f:j==3?.74f:1.f)
                +Z*(extent.z*(j*.6667f-1+g(-.158f,.208f))));
        }
        for(int j=0;j<n;j++){
            int next=(j+1)%n;
            for(int z=0;z<3;z++){
                int a=z*n+j,b=z*n+next;
                face(verts[a],verts[b],verts[b+n]);face(verts[b+n],verts[a+n],verts[a]);
            }
            face(o+Z*extent.z,verts[j+3*n],verts[next+3*n]);
            face(o-Z*extent.z,verts[next],verts[j]);
        }
    }
    void brazier(){
        float r=kind==Coal?.191f:.339f;
        spin({},{{.001f,0},{r*.72f,0},{r*.88f,.012f},{r,.076f},{r,.085f},{r*.96f,.088f},{r*.89f,.053f},{.001f,.052f}},
             iron,Iron,87,.017f);
        arc(Z*.078f,X*r,Y*r,0,tau,.007f,bronze*.54f,Metal,61);
        for(int j=0;j<130;j++){
            float f=g(.009f,.031f);
            V at=g.disk(r*.747f)+Z*g(.061f,.087f);
            lump(at,{1.65f*f,f,f},rgb(0x2c2421)*g(.66f,1.71f),Charcoal,g.angle());
        }
        for(int j=0;j<730;j++){
            V at=g.disk(r*.926f)+Z*g(.077f,.112f);
            float s=g(.00072f,.0075f);
            lump(at,{s*1.53f,s,s*.34f},rgb(0xafa796)*g(.52f,1.19f),Ash,g.angle());
        }
        root=Z*.092f;light=root+Z*.031f;
        if(kind==Fire){
            for(int i=0;i<9;i++){
                float a=i*2.37f;
                V top=Z*g(.129f,.263f)+g.disk(.075f);
                V base=Z*.099f+ray(a)*g(.217f,.287f);
                V d=unit(top-base),side=unit(cross(d,Z)),up=cross(side,d);
                float rad=g(.027f,.048f);
                m.tube({base,mix(base,top,.34f)+up*.003f,top},rad,rad*.83f,rgb(0x552a17)*g(.73f,1.31f),19,.217f,a,Bark);
                for(int j=0;j<6;j++)
                    arc(base-d*.00083f,side*(rad*j*.152f),up*(rad*j*.149f),.13f*j,5.16f+.11f*j,.00086f,rgb(0x985831),Timber,21);
            }
            root=Z*.145f;light=Z*.256f;
        }
        shot=kind==Coal?Camera{{.196f,-.702f,.598f},Z*.055f,.672f}:Camera{{.45f,-1.33f,.781f},Z*.263f,1.422f};
    }
    void incense(){
        spin({},{{0,0},{.048f,0},{.05f,.006f},{.038f,.013f},{.033f,.023f},{.052f,.036f},{.071f,.067f},
            {.073f,.084f},{.062f,.089f},{.059f,.08f},{.051f,.053f},{.001f,.043f}},bronze,Metal);
        for(float z:{.064f,.079f})arc(Z*z,X*.071f,Y*.071f,0,tau,.0031f,bronze,Gold);
        for(int i=0;i<140;i++){
            V at=g.disk(.058f)+Z*g(.063f,.077f);
            float f=g(.002f,.011f);lump(at,{f,f,f*.52f},rgb(0x766653),Ash,g.angle());
        }
        root={.024f,0,.193f};light=root;
        m.stick(Z*.055f,root,.0026f,.0023f,rgb(0x745036),10,Timber);
        m.stick(root-Z*.006f-X*.001f,root,.0023f,.0023f,white,10,Redtip);
        shot={{.061f,-.66f,.312f},{.029f,0,.207f},.766f};
    }
};
