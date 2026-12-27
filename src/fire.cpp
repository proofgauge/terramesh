#include "lens.hpp"
#include "volume.hpp"
static unique_ptr<Frame> frame;
extern "C" void setup(Request *q,float *data){
    omp_set_num_threads(q->threads);
    if(!device)device=rtcNewDevice(nullptr);
    frame=make_unique<Frame>(*q);auto &f=*frame;
    float *dst=data;
    for(auto v:{f.root,f.light,f.source,f.shot.eye,f.shot.at}){*dst++=v.x;*dst++=v.y;*dst++=v.z;}
    for(auto k:{f.cd,f.radius,f.shot.span,f.meanRoom.x,f.meanFlux.x})*dst++=k;
}
extern "C" void draw(float t,float power,float* stats,uint8_t* dst,float* layers){
    frame->paint(t,power,stats,dst,layers);
}
