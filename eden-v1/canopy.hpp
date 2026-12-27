#pragma once
#include "earth.hpp"
const string names[]={"fig","plane","almond","olive","pomegranate","date"};
const V bark=rgb(0x67513c);
void Landscape::blade(Mesh& m,V p,V aim,RNG& r,int kind,bool far){
    static V colors[]={rgb(0x5e8130),rgb(0x61823d),rgb(0x688f3f),rgb(0x768664),rgb(0x597838)};
    const float lengths[]={.212,.208,.106,.085,.063},widths[]={.181,.153,.03,.016,.018};
    V d=unit(aim);
    V a=unit(cross(Z,d)),side=unit(a+cross(d,a)*r(-.59,.59));
    V n=unit(cross(d,side));
    float l=lengths[kind]*r(.79,1.146);
    float w=widths[kind]*r(.83,1.14);
    V tint=colors[kind]*r(.63,1.45);
    leaves[names[kind]].note(l,w);
    if(kind>1 || far){
        m.blade(p,d*l,side,n*l*.105,w,tint,kind==3?OLIVE:LEAF,far?1:2,.171,l*.074);
        return;
    }
    // Deep sinuses, rounded fig lobes and the five pointed lobes of plane.
    vector<V> rim;
    int j=m.put(p+d*(.43f*l)+n*.017,n,tint*1.271f,l*.045);
    for(int sign:{-1,1}){
        float xs[]={0,.12,.225,.34,.37,.52,.612,.652,.698,.81,1};
        float ys[]={0,.32,.457,.148,.5,.446,.374,.104,.238,.135,0};
            float lobes[]={0,.329,.423,.207,.446,.48,.376,.167,.212,.176,0};
        for(int i=0;i<10;i++){
            int k=sign<0?i:10-i;
            float u=xs[k],v=ys[k];
            if(kind==1 && k==5){v=.28f;u=.494f;}
            if(kind==0){u=k==6?.61f:u;v=lobes[k];}
            rim.push_back(p+d*(l*u)+side*(w*v*sign)+n*(l*(.046f*sinf(pi*u)+r(-.013,.013))));
        }
    }
    for(auto q:rim)m.put(q,unit(n+unit(q-p)*.249f),tint*r(.657,1.119),len(q-p)*.116f);
    for(int i=0;i<20;i++)m.tri(j,j+1+i,j+1+(i+1)%20,LEAF);
}

void Landscape::palm(Mesh& m,V p,RNG& r,bool far){
    int n=far?20:46;
    for(int j=0;j<n;j++){
        float a=j*golden+r(-.15,.15),u=float(j)/n;
        V e=ray(a),side=cross(Z,e);
        float L=r(3.02,4.321),pitch=1.43f-u*1.336f;
        int pairs=far?60:73;
        V q=p;
        // Integrate equal arc-length steps before attaching pinnae on each side.
        vector<V> line{p};
        for(int h=1;h<=pairs*2;h++){
            float f=float(h)/(2*pairs);
            V tangent=e*cosf(pitch-f*.89f)+Z*sinf(pitch-f*.89f);
            q+=tangent*(L/(pairs*2));
            if(h%10==0||h==pairs*2)line.push_back(q);
            if(h>pairs){
                for(int s:{1,-1}){
                    V dir=unit(side*(s*r(.65,1.11))+tangent*.716f-Z*(.41f+u*.389f));
                    float len=r(.344,.664)*(.62f+.37f*sinf(5.2f*(f-.5f)));
                    float w=r(.018,.037);
                    m.blade(q,dir*len,unit(cross(dir,Z)),Z*(len*.128f),w,rgb(0x5d824e)*r(.58,1.367),LEAF,1,.21,len*.038);
                    leaves["pinna"].note(len,w);
                }
            }
        }
        leaves["frond"].note(L,.0);
        m.tube(line,.048,.006,rgb(0x907337),far?3:5,0,0,BARK);
    }
    for(int j=0;j<6;j++){
        V e=ray(j*golden);
        V q=p+e*.65f-Z*r(.42,.94);
        m.stick(p,q,.025,.014,rgb(0x926637),5);
        for(int k=0;k<(far?7:49);k++)m.oval(q+r.jitter(.138f),-Z*.056f,.026f,rgb(0xbc5a14)*r(.71,1.25),5,3);
    }
}

void Landscape::branch(Mesh& m,V p,V d,RNG& r,int kind,float L,float R,int depth,bool far){
    V q=p+d*L;
    V mid=mix(p,q,.52f)+r.jitter(.102f*L);
    bool fig=kind==0,plane=kind==1;
    V mat=fig?rgb(0x988877):plane?rgb(0x88735b):bark;
    m.tube({p,mid,q},R,max(.0035f,.435f*R),mat*r(.8,1.2),far?4:depth?9:4,R>.04?.128:.04,r.angle());
    if(depth){
        float a=atan2f(d.y,d.x);
        for(int j=0;j<3;j++){
            V aim=unit(d*.674f+ray(a+r(-.35,.35)+(j-1)*1.32f)+Z*r(-.69,1.29));
            branch(m,j?mid:q,aim,r,kind,L*r(.598,.946),R*.516,depth-1,far);
        }
    }else{
        float a=r.angle();
        // A secondary shoot every few internodes, with its own azimuth and length.
        RNG rr{hash32(r.seed+1831)};
        int lateral=far?11:6;
        for(int j=0;j<lateral;j++){
            float f=(j+.75f)/lateral;
            V b=f>.52f?mix(mid,q,(f-.52f)/.48f):mix(p,mid,f/.52f);
            V dir=unit(ray(a+golden*j)+Z*rr(-.731,1.13));
            V end=b+dir*rr(.36,.691);
            V line=mix(b,end,.51f)+Z*.071f;
            m.tube({b,line,end},.00851,.00253,mat,3);
            for(int z=0;z<(fig||plane?14:21);z++){
                float t=rr(.185,.989);
                V origin=t<.5?mix(b,line,t*2):mix(line,end,t*2-1);
                V e=unit(dir+ray(z*golden)*1.027+Z*rr(-.866,.66));
                blade(m,origin,e,rr,kind,far || kind!=0);
            }
        }
        int count=(fig||plane)?(far?6:10):(far?8:16);
        for(int i=0;i<count;i++){
            float f=.136f+.856f*(i+.2f)/count;
            V b=f>.52f?mix(mid,q,(f-.52f)/.48f):mix(p,mid,f/.52f);
            V dir=ray(a+i*golden);
            V e=unit(dir+Z*r(-.72,.94));
            V tip=b+e*r(.076,.238);
            m.stick(b,tip,.0039,.0017,mat,3);
            for(int v=0;v<(far?2:4);v++){
                V origin=mix(b,tip,1-v*.213f);
                blade(m,origin,e*.837f+ray(a+v*golden)+Z*r(-.868,.566),r,kind,far);
            }
            if(!plane&&r()<.088){
                int color=fig?0x793b50:kind==4?0xb44624:kind==3?0x342538:0x8a8946;
                float s=fig?.033:kind==4?.056:kind==3?.011:.021;
                size_t at=m.v.size();
                m.oval(b-Z*s,Z*(1.23*s),s,rgb(color)*r(.79,1.42),far?5:14,far?3:9);
                if(fig)for(size_t k=at;k<m.v.size();k++){
                    auto& v=m.v[k];
                    float t=sat((v.p.z-b.z+s)/(s*1.23f));
                    float w=1-.64f*t;
                    v.p=b+(v.p-b)*V{w,w,1.115f};
                    v.c=mix(v.c*V{.73f,.89f,1.104f},rgb(0x788442),t*t);
                }
            }
        }
    }
}

void Landscape::tree(int id,V p,float h,bool far){
    int serial=++count;
    unsigned seed=hash32(633331+serial);
    RNG r{seed};
    Mesh& m=far?remote:crowns;
    int start=m.v.size();
    bool palmTree=id==5;
    float trunk=palmTree?h:h*r(.296,.422);
    float rad=palmTree?.17f:h*(id==1?.051f:id==0?.055f:.043f);
    float phi=r.angle();
    V slope=ray(phi)*r(.084,.448);
    vector<V> line;
    int rings=far?6:22;
    for(int j=0;j<=rings;j++){
        float t=float(j)/rings;
        V q=p+Z*(t*trunk-.19f)+slope*(t*t)+ray(t*7+phi)*(.225f*rad);
        line.push_back(q);
        if(palmTree&&j&&j<rings){
            timber.tube({q-Z*.126f,q},.169,.20,rgb(0x775132),9,.112,r.angle());
        }
    }
    V top=line.back();
    V wood=id==1?rgb(0x927858):id==0?rgb(0x9a8567):bark;
    timber.tube(line,rad*(palmTree?1.04:1.36),rad*(palmTree?.86:.623),wood,far?9:38,palmTree?.057:.252,r.angle(),BARK,.697f,.71f);
    if(palmTree)palm(m,top,r,far);
    else{
        int forks=far?5:7;
        for(int j=0;j<forks;j++){
            V dir=unit(ray(phi+golden*j)+Z*(j?r(.21,1.56):2.314f));
            branch(m,top-Z*r(.01,.248),dir,r,id,h*r(.285,.458),rad*r(.329,.609),far?1:2,far);
        }
    }
    if(!far)for(int j=0;j<10;j++){
        V dir=ray(j*golden);
        V tip=p+dir*rad*r(2.4,4.6);
        V mid=mix(p,tip,.427f);mid.z=level(mid.x,mid.y)+rad*.156f;
        tip.z=level(tip.x,tip.y)-.117f;
        timber.tube({p+Z*rad*1.74f,mid,tip},rad*.42,.013f,bark,7,.16);
    }
    if(serial==1)support=line[rings*2/3];
    float maxz=0;
    for(int j=start;j<int(m.v.size());j++)maxz=max(maxz,m.v[j].p.z-p.z);
    if(trees)trees<<serial<<","<<names[id]<<","<<(far?"far":"near")<<","<<p.x<<","<<p.y<<","<<p.z<<","<<maxz<<","<<m.v.size()-start<<","<<seed<<"\n";
}
void Landscape::woodland(){
    vector<V> centers;
    auto add=[&](int id,float x,float y,float h,bool far){
        V p={x,y,level(x,y)};
        centers.push_back(p);
        assert(p.z>.03);
        tree(id,p,h,far);
    };
    add(0,-4.46f,1.766f,6.85f,false);
    add(1,5.074f,1.403f,8.764f,false);
    add(4,-7.75f,-3.37f,3.957f,false);
    add(3,7.971f,-3.976f,4.937f,false);
    add(2,-8.51f,7.401f,5.874f,false);
    add(5,7.78f,6.825f,7.64f,false);
    add(5,9.91f,4.876f,5.91f,false);
    add(4,4.352f,10.651f,4.561f,false);
    RNG r{82391};
    for(int j=0;j<520&&centers.size()<52;j++){
        V p={r(-26,26),r(-16,29),0};
        if(bank(p.x,p.y)<1.62f || (abs(p.x)<6.591f&&p.y<9))continue;
        bool free=true;
        for(auto c:centers)if(hypotf(p.x-c.x,p.y-c.y)<3.97f)free=false;
        if(!free)continue;
        int kind=r.pick(6);
        if(kind==5&&j%3)kind=1;
        float h=r(.677,1.243f)*(kind==5?8.28f:kind==4?4.769f:kind==1?8.89f:6.02f);
        add(kind,p.x,p.y,h,true);
    }
}
