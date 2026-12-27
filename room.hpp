#pragma once
// A fixed test room, in metres. Rays travel from z < 0 towards an opening
// in a thick stone wall. All camera, material and sample positions are fixed.
namespace studio {
constexpr float left=-2.50f,right=1.57f,ceiling=3.07f;
constexpr float xl=-1.32f,xr=-.21f,bot=.91f,top=2.27f,outer=.46f;
enum Surface { wall,trim,slab,wood,flooring,clay,inside };
struct Box { V a,b; int mat; };
const Box objects[]={
    {{left,0,-5},{right,ceiling,-4.85f},wall},
    {{left,0,-5},{right,.001f,0},flooring},
    {{left,ceiling,-5},{right,ceiling+.18f,0},wood},
    {{left-.5f,0,-5},{left,ceiling,0},wall},{{right,0,-5},{right+.5f,ceiling,0},wall},
    {{left,0,0},{xl,ceiling,outer},wall},{{xr,0,0},{right,ceiling,outer},wall},
    {{xl,0,0},{xr,bot,outer},wall},{{xl,top,0},{xr,ceiling,outer},wall},
    {{xl-.156f,bot-.14f,-.112f},{xr+.156f,bot,outer},slab},
    {{xl-.185f,top,-.06f},{xr+.185f,top+.225f,outer},slab},
    {{xl-.133f,bot,-.021f},{xl,top,outer},trim},{{xr,bot,-.021f},{xr+.134f,top,outer},trim},
    {{left,ceiling-.204f,-.476f},{right,ceiling,-.265f},wood},
    {{left,ceiling-.218f,-1.446f},{right,ceiling,-1.211f},wood},
    {{left,ceiling-.221f,-2.49f},{right,ceiling,-2.271f},wood},
    {{left,ceiling-.23f,-3.518f},{right,ceiling,-3.287f},wood},
    {{-.12f,.612f,-.629f},{1.36f,.685f,-.34f},wood},
    {{-.105f,.61f,-.338f},{1.36f,.687f,-.1f},wood},
    {{-.018f,.002f,-.571f},{.098f,.616f,-.159f},wood},
    {{1.139f,.001f,-.571f},{1.259f,.616f,-.159f},wood},
    {{.098f,.263f,-.372f},{1.139f,.343f,-.31f},wood}
};
struct Jar {V foot; float size;};
const Jar pots[]={{{.245f,.686f,-.33f},.93f},{{.932f,.686f,-.435f},.49f},
                  {{-1.86f,0,-.36f},1.41f},{{-1.59f,.002f,-.62f},.85f}};
struct Hit { float t=30; V n{},p{}; int mat=-1,id=-1; float edge=0; };
inline float nearFace(float a,float b,float d){return d>=0?a:b;}
inline bool intersects(V lo,V hi,V dir,V inv,float& dist,V& norm){
    float u=nearFace(lo.x,hi.x,dir.x)*inv.x,v=nearFace(lo.y,hi.y,dir.y)*inv.y,
          w=nearFace(lo.z,hi.z,dir.z)*inv.z;
    float enter=max(u,max(v,w));
    if(enter>=dist || enter<.00001f)return false;
    if(enter>nearFace(hi.x,lo.x,dir.x)*inv.x||enter>nearFace(hi.y,lo.y,dir.y)*inv.y||
       enter>nearFace(hi.z,lo.z,dir.z)*inv.z)return false;
    norm=u==enter?V{-copysignf(1,dir.x),0,0}:v==enter?V{0,-copysignf(1,dir.y),0}:V{0,0,-copysignf(1,dir.z)};
    dist=enter;
    return true;
}
inline void turned(V eye,V d,Jar jar,Hit& hit){
    V p=(eye-jar.foot)/jar.size;
    float t=-d.dot(p);
    V offset=p+d*t;
    if(offset.dot(offset)>.54f*.54f || t*jar.size>hit.t+.55f*jar.size)return;
    // A burnished earthenware vessel. The last four strips turn inwards.
    constexpr float profile[][2]={{0,.096f},{.015f,.103f},{.023f,.094f},{.048f,.109f},
        {.094f,.145f},{.163f,.175f},{.215f,.184f},{.267f,.181f},{.317f,.161f},
        {.364f,.120f},{.399f,.07f},{.411f,.064f},{.469f,.059f},{.474f,.073f},
        {.483f,.079f},{.495f,.077f},{.50f,.068f},{.494f,.057f},{.483f,.049f},
        {.397f,.051f},{.332f,.10f}};
    for(int j=1;j<21;j++){
        float y0=profile[j-1][0],y1=profile[j][0];
        float k=(profile[j][1]-profile[j-1][1])/(y1-y0);
        float r=profile[j-1][1]+k*(p.y-y0);
        float a=d.x*d.x+d.z*d.z-sq(k*d.y),b=p.x*d.x+p.z*d.z-r*k*d.y,c=p.x*p.x+p.z*p.z-r*r;
        float disc=b*b-a*c;
        if(disc<=0||fabsf(a)<1.e-8f)continue;
        for(float root:{-sqrtf(disc),sqrtf(disc)}){
            float s=(-b+root)/a;
            if(s<0 || s*jar.size>=hit.t)continue;
            V point=p+d*s;
            if(point.y<min(y0,y1)||point.y>max(y0,y1))continue;
            hit.t=s*jar.size;
            // Preserve the sharp foot and lip, interpolate tangents across
            // the curved belly so grazing light does not reveal cone rings.
            float tangent=k;
            if(j>=3 && j<=12){
                auto slope=[&](int a,int b){
                    return (profile[b][1]-profile[a][1])/(profile[b][0]-profile[a][0]);
                };
                float first=j==3?k:slope(j-2,j),last=j==12?k:slope(j-1,j+1);
                tangent=mix(first,last,sat((point.y-y0)/(y1-y0)));
            }
            hit.n=V{point.x,-(r+k*d.y*s)*tangent,point.z}.norm();
            if(d.dot(hit.n)>0)hit.n=hit.n*(-1);
            hit.mat=j>=18?inside:clay;
            hit.id=100;hit.edge=point.y;
        }
    }
}
inline Hit cast(V eye,V d){
    Hit hit;
    V inv{1/d.x,1/d.y,1/d.z};
    int i=0;
    for(auto &o:objects){
        if(intersects(o.a-eye,o.b-eye,d,inv,hit.t,hit.n)){
            hit.mat=o.mat;hit.id=i;
        }
        i++;
    }
    for(auto &jar:pots)turned(eye,d,jar,hit);
    hit.p=eye+d*hit.t;
    if(hit.id>=0 && hit.id<100){
        auto &o=objects[hit.id];
        V a=hit.p-o.a,b=o.b-hit.p,n=hit.n;
        hit.edge=min({min(a.x,b.x)+fabsf(n.x),min(a.y,b.y)+fabsf(n.y),min(a.z,b.z)+fabsf(n.z)});
    }
    return hit;
}
inline float frac(float v){return v-floorf(v);}
inline float distEdge(float a){return min(frac(a),1-frac(a));}
struct Finish{V rgb; float relief;};
inline Finish material(Hit h){
    Field f{880353};
    V p=h.p,n=h.n;
    float x=fabsf(n.x)>.1f?p.z:p.x,y=fabsf(n.y)>.1f?p.z:p.y;
    if(h.mat==clay||h.mat==inside){
        float ring=f.n(h.edge*150,.9f);
        float bands=ramp(.007f,.003f,fabsf(h.edge-.341f))+ramp(.004f,.002f,fabsf(h.edge-.357f));
        V pigment=mix(V{.391f,.149f,.066f},V{.135f,.050f,.026f},bands);
        return {pigment*(h.mat==inside?.115f:1.f),.9f+.06f*ring+.12f*f.n(p*57)};
    }
    float pore=f.fb(x*159,y*159,3,.69f),stain=f.fb(x*2.6f,y*2.6f,6,.60f);
    float n1=f.fb(x*19,y*19,4,.57f);
    if(h.mat==wood){
        if(h.id==17||h.id==18)swap(x,y);
        float grain=f.fb(x*2.7f,124*y+1.9f*stain,4,.65f);
        float seam=h.id==2?ramp(.002f,.012f,.221f*distEdge(x/.221f)):1;
        return {V{.193f,.091f,.035f},(.90f+.225f*grain+.155f*n1+.09f*pore+.14f*stain)
                       *(.4f+.6f*seam)*(1+.34f*ramp(.008f,.001f,h.edge))};
    }
    bool floor=h.mat==flooring,polished=h.mat==slab;
    float gouge=.005f*f.fb(x*13,y*13,4,.58f)+.0016f*pore;
    float height=floor?.596f:.319f;
    float row=(y+.063f+.006f*stain+gouge)/height;
    float width=(floor?.73f:.64f)*(1+.29f*prn(int(floorf(row))*37611u));
    float col=(x+gouge+.003f*n1)/width+.54f*f.n(floorf(row)*21,11);
    float joint=polished?h.edge:min(height*distEdge(row),h.mat==trim?1.f:width*distEdge(col));
    float worn=max(0.f,n1+.32f*pore-.4f);
    float gap=ramp(.004f,.014f+.007f*worn,joint);
    float block=f.pixel(int(floorf(col)),int(floorf(row)));
    float shade=.95f+.065f*stain+.052f*n1+.047f*pore-.18f*sq(sat(pore-.54f));
    float wash=polished||h.mat==trim?.91f:floor?.96f:ramp(-.77f,.73f,stain-.31f*n1+.25f);
    float lip=polished?.3f:(frac(row)>.5f?.17f:-.17f);
    shade*=1+wash*(.111f*block+(.42f+.085f*pore-gap*.05f)*(gap-1)+lip*gap*ramp(.036f,.009f,joint));
    if(!floor && h.mat==wall)
        shade*=1-ramp(.52f,0,p.y+.1f*n1+.06f*stain)*.27f;
    if(h.mat!=wall && !floor)shade*=1+.21f*ramp(.015f,0,h.edge);
    V albedo=floor?V{.426f,.345f,.254f}:mix(V{.754f,.692f,.59f},V{.573f,.477f,.339f},wash*.83f);
    return {albedo,shade};
}
inline float opening(V p,V d,float width){
    if(d.z<=.0001f)return 0;
    float nearz=max(.0001f,-p.z),farz=max(.0001f,outer-p.z);
    auto pane=[&](float distance){
        float t=distance/d.z,edge=.002f+width*t/d.z;
        float x=p.x+d.x*t,y=p.y+d.y*t;
        return ramp(-edge,edge,min({x-xl,xr-x,y-bot,top-y}));
    };
    return pane(nearz)*pane(farz);
}
inline float occlusion(Hit h){
    V p=h.p,n=h.n;
    float contact=min({p.x-left+fabsf(n.x),right-p.x+fabsf(n.x),
            p.y+fabsf(n.y),ceiling-p.y+fabsf(n.y),max(0.f,-p.z)+fabsf(n.z)});
    float a=.42f+.58f*ramp(-.044f,.511f,contact);
    if(p.z>=-.001f && h.mat!=wall)a=.92f;
    if(h.mat==wall && h.id>4){
        float r=min(max(xl-.132f-p.x,p.x-xr-.132f),2.f);
        float e=max({r,bot-p.y,p.y-top});
        float lintel=max({xl-.185f-p.x,p.x-xr-.185f,top-p.y,p.y-top-.225f});
        float sill=max({xl-.156f-p.x,p.x-xr-.156f,bot-.14f-p.y,p.y-bot});
        a*=1-.43f*expf(-25*max(0.f,min({e,sill,lintel})));
    }
    if(h.mat!=clay && h.mat!=inside){
        for(const Jar& j:pots){
            V q=(p-j.foot)/j.size;
            float dist=sqrtf(q.x*q.x+q.z*q.z+sq(q.y*.59f));
            a*=1-.86f*expf(-max(0.f,dist-.097f)*11.f);
        }
    }else a*=.35f+.65f*ramp(0,.13f,h.edge);
    if(h.mat!=wood){
        float width=max({-.14f-p.x,p.x-1.34f,-.64f-p.z,p.z+.10f});
        float below=sat((.86f-p.y)*2.4f);
        a*=1-.47f*below*expf(-3.4f*max(0.f,width));
        if(h.mat==flooring){
            float u=min(fabsf(p.x-.04f),fabsf(p.x-1.2f))-.06f;
            a*=1-.78f*expf(-16*max({0.f,u,-.57f-p.z,p.z+.159f}));
        }
        a*=1-.56f*expf(-15*max({0.f,width,fabsf(p.y-.65f)-.037f}));
    }
    return a;
}
inline float softBlock(V p,V d){
    if(p.x< -2.15f || p.z>-.1f)return 1;
    float k=1;
    for(auto j:pots){
        V r=(j.foot+V{0,.202f,0}*j.size-p)/j.size;
        float t=r.dot(d);
        if(t>0){
            V q=r-d*t;
            k*=ramp(.164f-.17f*t,.196f+.17f*t,sqrtf(q.dot(q)));
        }
    }
    if(p.y<.60f && d.y>0){
        float t=(.649f-p.y)/d.y;
        V q=p+d*t;
        float e=max({-.105f-q.x,q.x-1.36f,-.62f-q.z,q.z+.10f});
        k*=.12f+.88f*ramp(-.3f*t,.31f*t,e);
    }
    return k;
}
struct Light {
    const Sky& sky;
    const V* dome;
    int w,h;
    V rightAxis,front;
    V src[2],dir[2],bounce,tint;
    float radius[2];
    V global(V d)const{return rightAxis*d.x+V{0,d.y,0}+front*d.z;}
    V local(V d)const{return {d.dot(rightAxis),d.y,d.dot(front)};}
    Light(const Sky& s,const V* map,int width,int height,float az):sky(s),dome(map),w(width),h(height){
        front={sinf(az),0,cosf(az)}; rightAxis={cosf(az),0,-sinf(az)};
        int i=0;
        bounce={};
        for(const Source* sun:{&sky.sun,&sky.moon}){
            dir[i]=local(sun->dir); radius[i]=sun->size;
            src[i]=sun->beam*(sky.evaluate(sun->dir,64).clear*(i==0?s.attenuation:1));
            float k=sat(dir[i].z);
            float fraction=sat(1-outer*fabsf(dir[i].x)/((xr-xl)*max(.001f,k)))*
                           sat(1-outer*fabsf(dir[i].y)/((top-bot)*max(.001f,k)));
            bounce=bounce+src[i]*(k*fraction*.0135f+max(dir[i].y,0.f)*.0013f);
            i++;
        }
        V hemi{};
        constexpr int count=128;
        for(int j=0;j<count;j++){
            float z=(j+.5f)/count,a=j*2.399963f,r=sqrtf(1-z*z);
            V d{cosf(a)*r,sinf(a)*r,z};
            hemi=hemi+env(d)*(2*z/count);
        }
        tint=hemi;
        bounce=(bounce+hemi*.072f)*V{.91f,.777f,.61f};
    }
    V env(V d)const{
        V g=global(d);
        float u=.5f+atan2f(g.x,g.z)/(2*pi),v=.5f-asinf(clamp(g.y,-1.f,1.f))/pi;
        float x=u*w-.5f,y=clamp(v*h-.5f,0.f,h-1.001f);
        int i=int(floorf(x)),j=int(y);
        int u0=(i+w)%w,u1=(i+1)%w;
        auto a=dome+j*w;
        return mix(mix(a[u0],a[u1],x-i),mix(a[u0+w],a[u1+w],x-i),y-j);
    }
    V radiance(Hit h,V view)const{
        if(h.mat==-1){
            V ray=global(view),hill;
            if(landscape(sky,ray,hill))return hill;
            Layer air=sky.evaluate(ray,27);
            return air.radiance+sky.disc(ray,.0012f)*air.clear;
        }
        V p=h.p+h.n*.001f;
        Finish finish=material(h);
        V beam{},diff{};
        for(int j=0;j<2;j++){
            if(src[j].Y()<=0)continue;
            V d=dir[j];
            float incidence=max(0.f,h.n.dot(d));
            float a=incidence*opening(p,d,radius[j]);
            if(a<=0)continue;
            // Integrate visibility over the angular disk. The analytic
            // aperture test above rejects candidates well outside it.
            V right=V{0,1,0}.cross(d).norm(),up=d.cross(right);
            float sum=0;
            constexpr int K=19;
            for(int k=0;k<K;k++){
                float r=radius[j]*sqrtf((k+.5f)/K);
                float phi=k*2.399963f;
                V ray=(d+right*(r*cosf(phi))+up*(r*sinf(phi))).norm();
                if(cast(p,ray).mat==-1)sum+=max(0.f,h.n.dot(ray));
            }
            beam=beam+src[j]*(sum/K);
        }
        // Project the inner reveal onto the outer aperture, then integrate
        // in solid angle with separate intervals above and below the horizon.
        V c=V{(xl+xr)*.5f,(top+bot)*.5f,outer}-p;
        float z=max(.002f,c.z), expand=z/max(.0001f,-p.z);
        float x0=max(xl-p.x,(xl-p.x)*expand),x1=min(xr-p.x,(xr-p.x)*expand);
        float y0=max(bot-p.y,(bot-p.y)*expand),y1=min(top-p.y,(top-p.y)*expand);
        if(p.z>=0){
            x0=xl-p.x;x1=xr-p.x;y0=bot-p.y;y1=top-p.y;
        }
        if(h.n.dot(c)>-.9f && x1>x0 && y1>y0){
            float a=atan2f(x0,z),b=atan2f(x1,z);
            constexpr int N=6,M=4;
            for(int i=0;i<N;i++){
                float angle=mix(a,b,(i+.5f)/N);
                float sx=sinf(angle),cz=cosf(angle);
                float lo=atan2f(y0*cz,z),hi=atan2f(y1*cz,z);
                for(int positive=0;positive<=1;positive++){
                    float start=positive?max(0.f,lo):lo,stop=positive?hi:min(0.f,hi);
                    if(stop<=start)continue;
                    for(int j=0;j<M;j++){
                        float e=mix(start,stop,(j+.5f)/M);
                        V d{sx*cosf(e),sinf(e),cz*cosf(e)};
                        float wt=max(0.f,d.dot(h.n))*cosf(e)*(b-a)*(stop-start)/(M*N);
                        if(wt>0)diff=diff+env(d)*wt;
                    }
                }
            }
            if(h.mat!=clay && h.mat!=inside)diff=diff*softBlock(p,c.norm());
        }
        float ao=occlusion(h);
        float wallDistance=sqrtf(c.dot(c));
        V fill=bounce*((.095f+1.56f*expf(-1.04f*wallDistance))*(.96f-.55f*h.n.y-.32f*h.n.x));
        V skyspill=tint*(.269f*expf(-1.9f*wallDistance));
        return finish.rgb*(beam+(fill+diff+skyspill)*ao)*(max(.08f,finish.relief)/pi);
    }
};
} // namespace studio

extern "C" void room(const Sky *s,const V* dome,int dw,int dh,float az,int w,int h,V* out,unsigned char* label){
    studio::Light lighting(*s,dome,dw,dh,az*rad);
    V eye{-1.37f,1.56f,-4.66f};
    V f=(V{-.05f,.97f,-.32f}-eye).norm(),r=V{0,1,0}.cross(f).norm(),u=f.cross(r);
    float step=2*tanf(31*rad)/w;
    // A second pass resolves subpixel silhouette and light boundaries.
    // It casts new rays inside this pixel with no neighbouring colour taps.
    vector<unsigned char> ids(w*h);
    vector<float> luminance(w*h);
    auto ray=[&](float j,float i){
        return (f+r*((j+.5f-w*.5f)*step)+u*((h*.5f-i-.5f)*step)).norm();
    };
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<h;i++)for(int j=0;j<w;j++){
        V d=ray(j,i);
        auto hit=studio::cast(eye,d);
        out[i*w+j]=lighting.radiance(hit,d);
        label[i*w+j]=hit.mat+1;
        ids[i*w+j]=hit.id+1;
        luminance[i*w+j]=out[i*w+j].Y();
    }
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=1;i<h-1;i++)for(int j=1;j<w-1;j++){
        int id=i*w+j;
        bool edge=false;
        for(int a:{-1,1,w,-w})
            if(ids[id]!=ids[id+a] || luminance[id]>1.63f*luminance[id+a])edge=true;
        if(!edge)continue;
        V total=out[id];
        for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++){
            if(x==0 && y==0)continue;
            V d=ray(j+x/3.f,i+y/3.f);
            auto hit=studio::cast(eye,d);
            total=total+lighting.radiance(hit,d);
        }
        out[id]=total/9;
    }
}
