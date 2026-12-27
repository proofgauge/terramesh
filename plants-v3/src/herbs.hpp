#pragma once
#include "foliage.hpp"
void palm(Model& a){
    int lod=a.lod;
    Mesh& m=a.part[0];
    RNG r{a.seed};
    float h=7.72;
    V lean=r.disk(.66),sway=r.disk(.42);
    auto axis=[&](float t){return Z*(h*t)+lean*t+sway*sinf(t*pi);};
    vector<V> trunk;
    for(int i=0;i<=64;i++)trunk.push_back(axis(i/64.f));
    m.tube(trunk,.186,.162,rgb(0x866346),lod==2?10:36,.084,r.angle(),BARK,.8);
    // Helical ranks of diamond-shaped old petiole scars.
    for(int i=0;i<740;i++){
        float t=i/740.f,angle=i*golden;
        V e=ray(angle),s=cross(Z,e),p=axis(t)+e*(.181f-.016f*t);
        float w=.093f+.044f*t,sz=.162f+r(-.019,.027);
        V q=p+e*(.053f+.092f*powf(t,12));
        V col=rgb(0xb38a5d)*r(.65,1.2);
        int k=m.put(p-Z*sz,e-Z*.0f,col*.49f);
        m.put(p+s*w,unit(e+s),col*.73f);
        m.put(p+Z*sz,unit(e+Z),col);
        m.put(p-s*w,unit(e-s),col*.58f);
        m.put(q,e,col*1.16f);
        for(int j=0;j<4;j++)m.tri(k+j,k+(j+1)%4,k+4,BARK);
    }
    for(int j=0;j<22;j++){
        Mesh& b=a.part.emplace_back();
        RNG g{hash32(a.seed+unsigned(j))};
        float t=j/21.f;
        float angle=mix(1.49f,.12f,t),drop=mix(.22f,1.79f,t);
        // Shorter, weathered outer ranks expose the slender stipe.
        float L=mix(g(3.42,4.51),g(3.17,3.51),smooth((t-.57f)/.36f));
        auto frond=[&](float s){
            float u=angle-drop*s;
            return X*(L*(sinf(angle)-sinf(u))/drop)+Z*(L*(cosf(u)-cosf(angle))/drop)+Y*(.16f*sinf(s*4)*s);
        };
        vector<V> rachis;
        for(int i=0;i<=24;i++)rachis.push_back(frond(i/24.f));
        V color=mix(rgb(0x93a644),rgb(0x47673d),sat(t*1.42f));
        if(j>18)color=mix(color,rgb(0xaa7838),(j-18)/3.f);
        b.tube(rachis,.069,.0055,mix(color,rgb(0xcdb151),.51f),lod?5:10,0,0,LEAF,0,.66);
        int count=74+g.pick(38);
        for(int i=0;i<count;i++)for(int sign:{-1,1}){
            RNG f{hash32(g.seed+unsigned(i*57+sign))};
            float f0=(i+f(.05,.84))/count;
            float s=.248f+.75f*f0;
            V p=frond(s),d=unit(frond(s+.001f)-p);
            V n=unit(cross(d,Y));
            float l=.14f+.67f*powf(sinf(pi*powf(f0,.72f)),.74f);
            V v=unit(Y*sign+d*f(.59,1.08)+n*f(.02,.62)-Z*(.36f*t));
            V bend=n*(.17f*l)+Z*(l*.084f);
            if(lod==2 && i%4)continue;
            if(lod==1 && i%2)continue;
            b.blade(p,v*l,unit(cross(n,v)),bend,f(.027,.049)*(lod==2?3.87f:lod==1?1.87f:1),
                    color*f(.64,1.31),LEAF,lod==2?1:lod?3:6,.49f,.041f,.42f,f(-.23,.24));
        }
    }
    int n=103+r.pick(15);
    for(int j=0;j<n;j++){
        float t=(j+.1f)/n,a0=j*golden+r(-.19,.19);
        a.place(1+int(t*22),axis(1-.105f*t)+ray(a0)*.068f,a0,r(.84,1.08));
    }
    for(int j=0;j<9;j++){
        float a0=j*golden;
        V p=axis(.96f),q=p+ray(a0)*.71f-Z*.64f;
        m.tube({p,mix(p,q,.52f)+Z*.27f,q},.027,.012,rgb(0xad7534),6);
        for(int i=0;i<12;i++){
            V e=q+r.disk(.15f)-Z*r(.27,.62);
            m.stick(q,e,.004,.001,rgb(0xc4994f),3);
            for(int k=0;k<(lod==2?3:9);k++)
                m.oval(mix(q,e,r(.18,1))+r.disk(.029f),-Z*.03f,.016,rgb(0xd29130)*r(.61,1.24),5,3);
        }
    }
}
void flower(Mesh& m,V p,float size,V c,RNG r,int lod,bool poppy){
    V n=unit(Z+r.disk(.9)),e=unit(cross(n,X)),b=cross(n,e);
    int count=poppy?4:11;
    float angle=r.angle();
    for(int k=0;k<count;k++){
        float ph=tau*k/count+angle;
        V dir=e*cosf(ph)+b*sinf(ph),side=cross(n,dir);
        if(!poppy || lod==2){
            m.blade(p,dir*size+n*(size*r(-.23,.31)),side,n*(-size*.14f),size*(poppy?1.59:.45),c,PETAL,lod?1:3,-.15,.002);
            continue;
        }
        int N=lod?5:12;
        for(int i=0;i<=5;i++)for(int j=0;j<=N;j++){
            float t=(i+.1f)/5.1f,u=2.f*j/N-1;
            float h=t*t*.51f+.14f*u*u+.074f*sinf(9*u+k)*t;
            V v=p+(dir*(t*(1-.24f*u*u))+side*(u*sqrtf(t)*.83f)+n*h)*size;
            V shade=unit(n-dir*t+side*(u*.3f+.25f*cosf(9*u)));
            int a=m.put(v,shade,mix(rgb(0x29172a),c,smooth((t-.12f)*3))*(.96f+.21f*t),size*.109f*t);
            if(i&&j)m.quad(a-N-2,a-1,a,a-N-1,PETAL);
        }
    }
    m.oval(p+n*(.1f*size),n*(size*.21f),size*.29f,rgb(poppy?0x39242a:0xeab029),8,4,PETAL);
    if(poppy && lod==0)for(int j=0;j<17;j++)m.oval(p+n*size*.19f+ray(j*golden)*size*.32f,Z*.0018f,.001,rgb(0xffc965),4,2,PETAL);
}
void bramble(Model& a){
    RNG r{a.seed};int lod=a.lod;
    Mesh& m=a.part[0];
    for(int j=0;j<7;j++){
        Mesh& b=a.part.emplace_back();
        if(a.season=="winter")continue;
        V tint=mix(rgb(0x334721),rgb(0x778739),r());
        V q=X*.063f+Z*.035f;
        b.stick({},q,.0019,.0011,rgb(0x8a6e47));
        for(int k=-2;k<=2;k++){
            V d=ray(k*.88f)+Z*r(-.62,.12);
            broad(b,q,d*(.071f-.011f*abs(k)),.041f,tint*r(.71,1.33),lod,"thorn",r);
        }
        if(j%2)flower(b,q+Z*.018f,.019f,rgb(0xffdcd9),r,lod,false);
    }
    for(int i=0;i<16;i++){
        float a0=r.angle();
        V d=ray(a0)*r(.55,1.32),p0=r.disk(.32);
        float h=r(.52,1.08);
        vector<V> cane;
        for(int j=0;j<=26;j++){
            float t=j/26.f;
            V p=p0+Z*(sin(t*2.74f)*h)+d*(t*t)+r.disk(.028);
            cane.push_back(p);
            V normal=ray(a0+golden*j);
            if(j>2 && a.season!="winter")a.place(1+r.pick(7),p,a0+golden*j,r(.85,1.2));
            m.tube({p,p+normal*.018f+Z*.004f,p+normal*.024f-Z*.013f},.006,.00016,rgb(0xad623b),lod?3:6);
        }
        m.tube(cane,.012,.0026,rgb(0x7f4535),lod?5:8,.19,.46);
    }
}
void grasses(Model& a){
    bool reed=a.name=="reed",wheat=a.name=="wheat",dry=a.name=="dry_grass",spring=a.name=="spring_grass";
    int lod=a.lod;
    RNG r{a.seed};
    for(int j=0;j<9;j++){
        Mesh& m=a.part.emplace_back();
        RNG g{hash32(a.seed+j)};
        bool straw=dry || wheat || a.season=="winter";
        V color=straw?mix(rgb(0xc19242),rgb(0xead68c),g()):mix(rgb(0x607b27),rgb(0x90a844),g());
        if(wheat && a.season=="spring")color=mix(color,rgb(0x89a345),.67f);
        V st=mix(color,rgb(0xb09755),.24f);
        // A uniform load bends the culm, then the heavier head pulls the
        // terminal tangent over further. The curve is continuous at the neck.
        float H=reed?2.15f:wheat?.82f:dry?.34f:.23f;
        bool old=reed && j==8, young=reed && j<5;
        if(old){
            H*=.497f;
            st=rgb(0x936638);
            color=rgb(0xb68248);
        }
        float tilt=g(.012,.16),load=wheat?g(.005,.018):reed?.008f:dry?.25f:.45f;
        if(wheat)tilt=g(-.016f,.028f);
        if(reed)tilt=g(-.022f,.075f);
        auto curve=[&](float t){
            return (X*(tilt*t+load*t*t*t)+Z*(t-load*.43f*powf(t,5)))*H;
        };
        vector<V> p;
        for(int i=0;i<=14;i++)p.push_back(curve(i/14.f));
        float rad=reed?.008f:wheat?.0024f:.0012f;
        m.tube(p,rad,rad*.49f,st,lod?4:7,0,0,DRY);
        int n=reed?12:wheat?6:dry?5:7;
        for(int i=0;i<n;i++){
            float t=.03f+.74f*i/n;
            V q=curve(t);float ang=i*pi+g(-.69,.69);
            if(reed||wheat)ang+=j*golden;
            float l=reed?g(.4,.6):wheat?g(.16,.28):dry?g(.09,.17):g(.09,.2);
            float w=reed?g(.015,.03):wheat?g(.007,.012):dry?g(.003,.007):g(.002,.005);
            V d=(ray(ang)*g(.49,.83)+Z*g(-.12,.59))*l;
            if(lod==2 && i%2)continue;
            m.blade(q,d,cross(Z,ray(ang)),Z*(l*.31f),w*(lod==2?1.85f:1),color*g(.81,1.18),straw?DRY:LEAF,
                    lod==2?2:lod?4:9,.34f,.033f*l,.43f,g(-.84,.84));
        }
        V v=p.back(),axis=unit(v-p[p.size()-2]);
        if(reed){
            // A curved rachis with soft lateral branchlets and drooping silky glumes.
            float L=young?g(.307f,.339f):g(.354f,.38f);
            float alpha=young?g(.571f,.738f):g(.813f,.981f);
            V hair=mix(rgb(0xc89e68),rgb(0xe5dbc1),g(.17f,.84f));
            if(young)hair=mix(hair,rgb(0xb19472),.442f);
            if(old){
                // Snapped dry stalk with a split section hinged at the break, no glumes.
                vector<V> split;
                for(int k=0;k<10;k++){
                    float f=k/9.f;
                    split.push_back(v+X*(.249f*f)+Z*(.18f*f+.066f*sinf(pi*f)));
                }
                m.tube(split,.0049f,.0042f,rgb(0xc19357),lod?3:5,0,0,DRY);
                for(int k=0;k<8;k++){
                    V e=ray(k*golden);
                    m.blade(v+e*.004f,e*g(.003,.014)+Z*g(.026,.083),cross(Z,e),X*.001f,.002f,st,DRY,1);
                }
                continue;
            }
            auto panicle=[&](float t){
                float p=alpha*(.47f+1.06f*t),base=.47f*alpha;
                return v+(X*(cosf(base)-cosf(p))+Z*(sinf(p)-sinf(base)))*(L/(alpha*1.06f));
            };
            vector<V> spine;
            for(int i=0;i<=9;i++)spine.push_back(panicle(i/9.f));
            m.tube(spine,.0037f,.00031f,hair*.79f,lod?3:5,0,0,DRY);
            int fans=lod==2?22:lod?45:56;
            for(int k=0;k<fans;k++){
                RNG f{g.seed+unsigned(178*k)};
                float t=k/float(fans),ang=k*golden;
                V n=unit(panicle(t+.01f)-panicle(t));
                V side=unit(cross(n,Y)),radial=side*cosf(ang)+Y*sinf(ang);
                V start=panicle(t);
                float l=f(.067f,.139f)*(1-.85f*t);
                V end=(n+radial*(young?f(.136f,.31f):f(.49f,.85f))+X*.16f-Z*(young?.125f:.31f))*l;
                V arc=(radial*(young?.054f:.175f)+Z*.121f)*l;
                V color=mix(hair,rgb(0xf4edda),f(.04f,.46f));
                m.blade(start,end,cross(n,radial),arc,lod==2?.022f:lod?.011f:.0042f,color,DRY,lod?1:3,.13f,.013f);
                int count=lod==2?0:lod?5:15;
                for(int i=0;i<count;i++){
                    float t0=(i+.21f)/count;
                    V base=start+end*t0+arc*(4*t0*(1-t0));
                    V strand=unit(end+arc*(4-8*t0)+f.jitter(.028f)-Z*.013f);
                    V delta=strand*f(.017f,.043f)+radial*(young?.0025f:.0085f);
                    m.blade(base,delta,ray(f.angle()),Z*.003,lod?.0065f:.0041f,color*f(.81,1.19),DRY,1,.14,.009f);
                }
            }
        }
        if(wheat){
            float a0=g(.424f,.842f);
            float shift=(j-4)*5.19f*pi/180;
            axis=ray(shift)*sinf(a0)+Z*cosf(a0);
        }
        if(wheat || dry){
            V e=unit(cross(Y,axis)),b=cross(axis,e);
            float L=wheat?.084f:.06f;
            m.stick(v,v+axis*L,.0018,.001,st);
            int sections=wheat?19:13;
            for(int k=0;k<sections;k++){
                float u=float(k)/sections;
                V start=v+axis*(u*L);
                for(int side=-1;side<=1;side++){
                    RNG q{g.seed+unsigned(k*58+side)};
                    V out=e*((k%2?1:-1)*.68f)+b*(side*.79f)+q.disk(.12f);
                    float thick=wheat?.00374f:.00185f;
                    V d=unit(out+axis*1.49f)*(wheat?.00615f:.0069f);
                    V col=mix(rgb(0xc38d36),rgb(0xf7dc91),q());
                    if(wheat)col=mix(rgb(0xb87527),rgb(0xffe1a3),q(.16,.956))*(.89f+.142f*sin(1.42f*k));
                    if(lod==2 && side!=0)continue;
                    if(lod==2)thick*=2.46f;
                    m.oval(start+d,d,thick,col,lod?4:7,lod?2:4,DRY);
                    V awn=(axis+out*(wheat?.551f:.32f))*q(.021,wheat?.047:.056);
                    m.blade(start+d*1.75f,awn,unit(cross(out,axis)),out*.001f,lod?.00125:wheat?.00089:.0007,wheat?mix(col,rgb(0xfbe18a),.29f):col,DRY,1,.2,.002);
                }
            }
        }
    }
    if(dry)for(auto& m:a.part)for(auto& q:m.v){
        float u=smooth((q.p.z-.004f)/.351f);
        q.c=q.c*.18f+mix(rgb(0x4a240d),rgb(0xf4d786),u)*.82f;
    }
    int count=reed?20:wheat?35:dry?48:67;
    for(int j=0;j<count;j++){
        V p=r.disk(reed?.37f:wheat?.198f:.15f);
        if(reed||wheat){
            // A square wheat patch, 0.4 m wide before the overall height fit.
            if(wheat){
                p={.066f*(j%6-2.5f)+r(-.023,.023),.056f*(j/6-3.f)+r(-.021,.021),0};
            }else p.z=-.031f;
            if(reed){
                // Two cycles of six closed, three open, one snapped.
                int stage=(j*7+int(a.seed%10))%10;
                int idx=stage<6?(j+stage)%5:stage<9?5+stage-6:8;
                a.place(1+idx,p,r(-.143,.143),r(.863f,1.041f));
            }else{
                a.place(1+(j<9?j:r.pick(9)),p,r(-.143,.143),r(.887f,1.041f));
            }
        }else if(dry){
            p=r.disk(.218f);
            a.place(1+(j<9?j:r.pick(9)),p,r.angle(),(j==0?.079f:.114f+.938f*powf(r(),1.12f)));
        }else a.place(1+r.pick(9),p,r.angle(),r(.65,1.07));
    }
    if(dry){
        Mesh& stubble=a.part[0];
        for(int j=0;j<219;j++){
            V p=r.disk(.324f);
            float l=r(.026,.09);
            int n=lod==2?1:lod?2:4;
            for(int k=0;k<n;k++){
                V e=ray(r.angle()),c=mix(rgb(0x8f713b),rgb(0xdee097),r());
                stubble.blade(p,e*(l*r(.28f,.69f))+Z*l,cross(Z,e),Z*(l*.17f),r(.0028,.0069),c,DRY,1,.24,.006);
            }
        }
        for(auto& q:stubble.v){
            float u=smooth(q.p.z/.071f);
            q.c=q.c*.19f+mix(rgb(0x411c0b),rgb(0xe9c065),u)*.81f;
        }
        for(int i=0;i<(lod?64:136);i++){
            V p=r.disk(.349f)+Z*.003f,e=ray(r.angle());
            V color=mix(rgb(0xac792e),rgb(0xf1dea4),r());
            stubble.blade(p,e*r(.06,.191)+Z*.003,cross(Z,e),Z*r(.002,.018),.0052f,color,DRY,lod?1:2,.22f,.0001f);
        }
    }
    if(spring && a.season!="winter"){
        Mesh& m=a.part[0];
        for(int j=0;j<23;j++){
            bool red=j%4==0;
            V p=r.disk(.178),d=r.disk(.118f),tip=p+d+Z*r(.22,.416);
            m.tube({p,mix(p,tip,.53f)+r.disk(.043),tip},.00146,.00087,rgb(0x64903b),5,0,0,LEAF);
            flower(m,tip,red?.026f:.013f,rgb(red?0xef4221:0xfff7d5),r,lod,red);
        }
    }
}
