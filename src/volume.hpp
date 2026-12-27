#pragma once
struct Layer{V flame,smoke;float alpha=0;V speck;};
struct Frame:Stage{
    using Stage::Stage;
    vector<Layer> field;
    vector<float> shaft;
    double target=-1;
    float stabilise(float strength,bool calibrate);
    void media(float t);
    void paint(float t,float strength,float* stats,uint8_t* dst,float* layers);
};
float wave(float radians){return .5f+.5f*sinf(radians);}
float logistic(float a,float k){return smooth(.5f+.5f*a/k);}
void Frame::media(float t){
    field.assign(w*h,Layer{});
    float seed=r.seed*1.73421f;
    auto dotlight=[&](V p,float width,V c,float rate=1.f){
        V o=project(p);
        float a=max(.93f,width*o.z),b=a*rate;
        float depth=len(p-shot.eye);
        for(int j=max(0,int(o.y-b));j<=min(h-1,int(o.y+b));j++)for(int i=max(0,int(o.x-a));i<=min(w-1,int(o.x+a));i++){
            float r2=sq((i+.5f-o.x)/a)+sq((j+.5f-o.y)/b);
            if(r2<1&&depth<buffer[j*w+i].depth)field[j*w+i].speck+=c*sq(1-r2);
        }
    };
    if(kind==Dust){
        RNG dust{unsigned(r.seed+974)};
        for(int j=0;j<5600;j++){
            V q={dust(-1.08f,.763f),dust(-.169f,.675f),dust(.047f,1.289f)};
            float phase=dust.angle();
            q.x+=.071f*r.wind*t+.029f*sinf(t*1.47f+phase+q.z*3);
            q.y+=.027f*cosf(.722f*t+phase+q.x*6);
            q.z+=.032f*sinf(.853f*t+q.x*6+phase)-.012f*t;
            float heat=beam(q)*(.37f+.54f*wave(1.72f*t+phase));
            float s=dust(.00058f,.0021f),brightness=dust(.192f,1.42f);
            if(heat>0)dotlight(q,s,source*(brightness*heat));
        }
        bool fresh=shaft.empty();
        if(fresh)shaft.resize(w*h);
        #pragma omp parallel for schedule(dynamic,8)
        for(int y=0;y<h;y++)for(int x=0;x<w;x++){
            V d=direction(x+.5f,y+.5f);
            int k=y*w+x;
            float v=0;
            if(fresh)for(int j=0;j<64;j++){
                float u=.034f+.059f*j;
                if(u>buffer[k].depth)break;
                v+=beam(shot.eye+d*u)*.059f;
            }
            if(fresh)shaft[k]=1-expf(-.354f*v);
            field[k].alpha=shaft[k];
            field[k].smoke=V{.481f,.359f,.178f}*field[k].alpha;
        }
        return;
    }
    if(kind==Coal)return;
    bool small=lamp();
    float walk=kind==Torch?1.f:0;
    // Integrate thin sections up the plume. Each section has a hot annulus and
    // a cooler, fuel-rich core. Projection uses its depth against the solid mesh.
    if(kind!=Incense){
        int count=small?1:kind==Fire?28:16;
        RNG hot{unsigned(r.seed*933+721)};
        for(int j=0;j<count;j++){
            float phase=seed+golden*j;
            float ht=small?1:hot(.39f,1.09f);
            float a=small?.105f:hot(.028f,.077f);
            V start=root;
            if(!small){
                V q=hot.disk(kind==Fire?.169f:.038f);
                start+=q;
                start.z+=hot(-.048f,.009f);
                ht*=1-.31f*len(q)/.17f;
            }
            float speed=small?1.12f:1.481f;
            int N=clamp(int(size*ht*project(start).z*1.48f),60,480);
            for(int l=0;l<N;l++){
                float v=(l+.5f)/N;
                float u=v*ht;
                float local=t-u*(small?.648f:.901f);
                float bend=walk*(-.594f+.081f*sinf(t*10.429f-u*2.18f));
                float breeze=r.wind*(small?.89f:.638f)+bend;
                float flow=.36f*sinf(4.75f*local+seed)+.278f*sinf(6.33f*local+seed*.53f)
                          +.31f*sinf(9.4f*local+phase+v*1.73f)+.21f*sinf(11.77f*local+phase*.38f+v*6.33f);
                float roll=.51f*sinf(speed*4.39f*local+phase+v*4)+.42f*cosf(speed*3.32f*local+phase+v*9.71f);
                float tip=1.f+(small?.064f:.179f)*(.7f*sinf(3.27f*t+phase)+.48f*sinf(4.939f*t+phase*.35f));
                float neck=small?.348f+.652f*smooth(v*4.07f):.68f+.32f*smooth(v*7);
                float width=neck*powf(max(.0001f,1-v),small?.843f:.613f);
                width*=1+roll*(small?.093f:.331f)+flow*(small?.091f:.46f);
                if(!small)width*=1+.218f*sinf(16*v-6.11f*t+phase)+.211f*sinf(34*v-11.54f*t+phase);
                if(!small){
                    float tears=sin(26.4f*v-10.7f*t+phase*3.728f)+.54f*cosf(41.3f*v-13.64f*t+phase);
                    width*=max(.014f,1+v*.743f*tears);
                }
                float radius=size*a*width;
                if(radius<=0)continue;
                float x=u*((.16f+.84f*u)*breeze+(.12f+.88f*v)*flow*(small?.174f:.321f));
                float y=roll*u*(small?.047f:.145f);
                V p=start+V{x,y,u*tip}*size;
                if(!small){
                    float lobe=2.82f*phase-8.44f*t+v*19+2.14f*sinf(3.7f*phase+v*11.41f-4.59f*t);
                    p.x+=size*(.019f*sinf(lobe)+.005f*sinf(39*v-12*t+phase))*v;
                    p.z+=size*.011f*v*cosf(lobe);
                }
                if(kind==Fire)p=p-(start-root)*(.599f*v);
                V o=project(p);
                float scale=o.z;
                float rad=radius*scale;
                float thickness=max(1.28f,rad*(small?.217f:.484f)+.68f);
                float extent=max(.94f,rad*1.34f);
                float dz=size*ht*scale/N;
                float decrease=min(1.f,rad/.95f);
                float depth=len(p-shot.eye)-.16f*radius;
                float wick=small?smooth(1-v*4.99f):0;
                float energy=small?4.23f:kind==Fire?.814f:1.021f;
                float inner=small?.196f:.154f;
                float hollow=(small?.985f:.972f)*smooth(1-(v-inner)*2.29f);
                for(int b=max(0,int(o.y-thickness));b<=min(h-1,int(o.y+thickness));b++){
                    float q=sq((b+.5f-o.y)/thickness);
                    if(q>1)continue;
                    for(int i=max(0,int(o.x-extent));i<=min(w-1,int(o.x+extent));i++){
                        int k=b*w+i;
                        if(depth>buffer[k].depth)continue;
                        float f=(i+.5f-o.x)/extent;
                        float s=f*f+q;
                        if(!small)s+=.181f*sinf(8.5f*f+phase+14*v-local*5.7f)*f+.076f*sinf(11*f-32*v+phase+t*9.1f)*f;
                        if(s>=1)continue;
                        float d=sqrtf(1-s);
                        float chord=d-hollow*sqrtf(max(0.f,.523f-s));
                        float mix0=clamp((1-v*v)*(.9f-.45f*s)+.092f*flow,0.f,1.f);
                        V c=mix(V{1.18f,.071f,.003f},small?V{1.39f,.94f,.341f}:V{1.65f,.612f,.136f},mix0*mix0);
                        if(small)c=mix(c,V{.006f,.099f,.678f},smooth((.239f-v+.047f*(s-.5f))*9.6f));
                        float hot=energy*chord*decrease*(.28f+.72f*width)*dz/thickness;
                        hot*=smooth((1-v)*7)*smooth((1-s)*3.39f)*(.97f-.42f*wick);
                        field[k].flame+=c*hot;
                    }
                }
            }
        }
    }
    if(!small&&kind!=Incense){
        for(int i=0;i<(kind==Fire?14:6);i++){
            float life=.861f+.314f*rnd(i+3);
            float age=t/life+golden*i*.59f;
            float phase=seed+3.66f*i+floorf(age)*1.91f;
            float u=fract(age);
            V loc={.19f*cosf(phase)+u*(.42f*sinf(phase*.694f)+r.wind*.83f-.288f*walk),
                   .076f*sinf(phase),.049f+.84f*u+.193f*sin(u*pi)};
            float b=sq(sinf(u*pi))*(.56f+.85f*wave(phase));
            dotlight(root+loc*size,.0059f*size,V{2.71f,.681f,.074f}*b,1.89f);
        }
    }
    // Smoke filaments travel up a curving stream tube. Broad smoke uses
    // separated cores and particles from multiple release sites.
    bool incense=kind==Incense;
    int threads=small?3:incense?10:12;
    for(int j=0;j<threads;j++){
        V src=root+Z*(size*(small?.79f:incense?.019f:.49f));
        float seed0=seed+j*golden;
        float height=incense?size:small?size*3.748f:size*1.86f;
        float speed=incense?2.07f:small?1.29f:1.737f;
        if(!small&&!incense)src+=ray(seed0)*size*(kind==Fire?.23f:.086f);
        int N=clamp(int(project(src).z*height*1.39f),90,490);
        for(int i=0;i<N;i++){
            float u=(i+.5f)/N;
            float flow=t-speed*u;
            float a=seed+3.51f*flow,b=seed0+2.42f*flow;
            float drift=u*(r.wind*(small?.63f:.87f)-.46f*walk);
            float k=smooth(u*2.7f);
            float loop=1.12f*flow+3.1f*u+seed;
            float curl=.126f*sinf(a+.379f*sinf(6*u))+(.062f+.041f*k)*cosf(1.67f*a-loop);
            float x=drift+u*(curl+.131f*k*cosf(b)+.052f*k*sinf(a*2.68f+b+13*u));
            float y=.11f*u*sinf(a*.772f+b*.541f)+.093f*u*cosf(a+1.4f);
            float z=u+.057f*k*sinf(b+3*a)+.037f*k*cosf(b+a);
            V p=src+V{x,y,z}*height;
            V o=project(p);
            float range=len(p-shot.eye);
            float radius=(incense?.0054f:small?.0061f:.017f)+u*(incense?.025f:small?.071f:.129f);
            radius*=1+.364f*sinf(b+2.72f*a);
            float rad=max(1.07f,o.z*height*radius);
            float density=(incense?.076f:small?.044f:.036f)*o.z*height/(N*rad);
            density*=smooth(u*25)*powf(1-u,1.39f)*(.94f+.39f*sinf(7.93f*flow+seed0)+.28f*sinf(a-11*u));
            V tint=mix(incense?V{.836f,.631f,.493f}:V{.32f,.247f,.224f},V{.174f,.211f,.281f},smooth(3*u));
            for(int v=max(0,int(o.y-rad));v<=min(h-1,int(o.y+rad));v++){
                float dz=sq((v+.5f-o.y)/rad);
                if(dz>=1)continue;
                for(int x=max(0,int(o.x-rad));x<=min(w-1,int(o.x+rad));x++){
                    int id=v*w+x;
                    auto &d=field[id];
                    if(buffer[id].depth<range)continue;
                    float m=1-dz-sq((x+.5f-o.x)/rad);
                    if(m<=0)continue;
                    float a=min(.75f,m*m*density);
                    d.smoke+=tint*(a*(1-d.alpha));
                    d.alpha+=a*(1-d.alpha);
                }
            }
        }
    }
}
float curve(float v){return sat((v*(2.51f*v+.03f))/(v*(2.43f*v+.59f)+.14f));}
V grade(V c){return {curve(c.x),curve(c.y),curve(c.z)};}
void Frame::paint(float t,float strength,float *stats,uint8_t *dst,float *layers){
    if(target<0&&kind!=Coal){carry(1.75f);media(1.75f);stabilise(1,true);}
    carry(t);media(t);
    float gain=kind==Coal?1.f:stabilise(strength,false);
    stats[6]=gain;stats[7]=light.x;stats[8]=light.y;stats[9]=light.z;
    double bg=0,total=0,energy=0,area=0,cx=0,cy=0;
    #pragma omp parallel for reduction(+:bg,total,energy,area,cx,cy) schedule(static)
    for(int k=0;k<w*h;k++){
        auto &b=buffer[k];auto &f=field[k];
        V room=b.base+b.radiance*strength;
        float burn=strength;
        if(kind==Coal){
            float x=float(k%w)/w,y=float(k/w)/h;
            burn*=1+.211f*sinf(1.337f*t+16*x+6*y+1.38f*sinf(15*y));
        }
        V embers=b.coal*burn;
        f.flame=f.flame*gain;f.speck=f.speck*gain;
        if(kind==Incense)f.smoke=f.smoke*gain;
        V radiance=room+embers+f.flame;
        V color=grade(radiance*(1-f.alpha)+f.smoke+f.speck);
        bg+=Yvalue(grade(room));total+=Yvalue(color);
        double g=Yvalue(f.flame+embers+f.speck+f.smoke);
        energy+=g;cx+=g*(k%w);cy+=g*(k/w);area+=f.alpha;
        if(layers){
            int l=k*17;
            for(V component:{room,embers,f.flame,f.smoke,f.speck}){
                for(float val:{component.x,component.y,component.z})layers[l++]=val;
            }
            layers[l++]=f.alpha;layers[l]=b.depth;
        }
        if(dst){
            int m=k*3;
            for(float val:{color.x,color.y,color.z})dst[m++]=uint8_t(powf(val,1/2.2f)*255+.5f);
        }
    }
    int i=0;
    for(double d:{bg/(w*h),total/(w*h),energy/(w*h),area/(w*h),cx/max(.0000001,energy),cy/max(.0000001,energy)})
        stats[i++]=d;
}


// Conserve the display-linear energy of the luminous volume, never rescale the
// surroundings. The reference is taken at a fixed time, so frame order is free.
float Frame::stabilise(float power,bool calibrate){
    struct Term{V base,layer;};
    vector<Term> taps;
    double pedestal=0;
    for(int j=0;j<w*h;j++){
        const auto &f=field[j];
        if(f.alpha==0&&Yvalue(f.flame+f.speck)==0)continue;
        if(kind==Dust&&Yvalue(f.speck)==0)continue;
        const Pixel &b=buffer[j];
        V room=b.base+(b.radiance+b.coal)*power;
        V c=room*(1-f.alpha);
        V light=f.flame*(1-f.alpha)+f.speck;
        if(kind==Incense)light+=f.smoke;
        else c+=f.smoke;
        pedestal+=Yvalue(grade(kind==Dust?c:room));
        taps.push_back({c,light});
    }
    auto energy=[&](float scale){
        double e=0;
        for(auto &q:taps)e+=Yvalue(grade(q.base+q.layer*scale));
        return e-pedestal;
    };
    if(calibrate){target=max(0.,energy(kind==Torch||kind==Fire?.77f:1.f));return 1;}
    if(taps.empty()||target==0)return 1;
    float a=.0078125f,b=32;
    for(int j=0;j<24;j++){
        float m=(a+b)*.5f;
        if(energy(m)<target*power)a=m;
        else b=m;
    }
    return (a+b)*.5f;
}
