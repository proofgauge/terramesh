#pragma once
// Distant hills belong to the viewing camera, never to the lighting dome.
// Use a continuous circular domain so bearings on either side of south join.
inline bool landscape(const Sky& s, V v,V& pixel){
    if(v.y>.145f)return false;
    Field f{29017};
    V d=V{v.x,0,v.z}.norm();
    float x=d.x,z=d.z;
    constexpr float height[]={.042f,.016f,-.013f,-.053f,-.102f,-.184f,-2.f};
    constexpr float air[]={.47f,.287f,.155f,.088f,.052f,.022f,.005f};
    for(int i=6;i>=0;i--){
        float w=3.08f-.32f*i;
        float ridge=height[i]+(.037f+.008f*i)*f.fb(w*x+13*i,w*z+8,8,.48f);
        float grain=f.fb(x*78+41*i,z*78,4,.69f);
        ridge+=.006f*max(0.f,grain-.38f)*ramp(1,5,i);
        if(v.y>ridge)continue;
        float path=ridge-v.y;
        float tone=.55f+.19f*f.fb(x*32+v.y*85+10*i,z*39+v.y*129,6,.64f);
        float cover=sat(f.fb(x*9+v.y*21+i*3,z*10-v.y*12,6)+.53f*f.fb(x*97+v.y*188+i,z*109+v.y*378,4,.6f)+.23f);
        float key=sat(-d.dot(s.light)*.4f+.33f);
        V diffuse=s.ambient*.23f;
        V sun=s.sun.beam*(s.attenuation*.135f*key*max(0.f,s.sun.dir.y));
        V ground=(diffuse+sun)*mix(V{.87f,.65f,.41f},V{.15f,.17f,.088f},cover)
                   *(tone*(.75f+.19f*ramp(.06f,0,path))*(1-s.wx.amount*.46f));
        V horizon=s.clearAir(V{x,.024f,z}.norm());
        V haze=mix(horizon,s.ambient,.95f-.51f*ramp(-5,10,s.sun.angle));
        haze=haze*mix(V{.44f,.55f,.82f},white,ramp(-5,6,s.sun.angle));
        pixel=ground*(.31f+.69f*ramp(-5,10,s.sun.angle))+haze*(air[i]*(1+s.air.dust*.86f)*(.87f+.13f*tone));
        return true;
    }
    return false;
}
