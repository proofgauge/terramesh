#include "grove.hpp"
// Compare both coincident vertices after the same two transformations as the renderer.
int main(){
    Orchard orchard;
    orchard.populate();
    puts("tree,frames,leaves_per_frame,root_pairs,max_mm,first_lag_ms,last_lag_ms,max_delta_mm");
    for(size_t j=0;j<12;j++){
        const auto& o=orchard.objects[j];
        auto& a=*o.m;
        Wind wind(a,orchard.wind*o.force,o.at+orchard.offset,orchard.direction);
        Rot spin(o.yaw);
        size_t count=0;
        float gap=0,lo=1,hi=0,speed=0;
        for(auto& node:a.nodes){
            if(!node.mesh)continue;
            Mesh& mesh=a.part[node.mesh];
            auto& links=orchard.links[&mesh];
            Rot rot(o.yaw+node.yaw);
            V p=spin(node.base);
            auto root=wind.root(p);
            for(auto pair:links){
                count++;
                const Vertex &u=mesh.v[pair[0]],&v=mesh.v[pair[1]];
                auto swing=wind.local(u.p,u.flex,node.mesh);
                auto twig=wind.local(v.p,v.flex,node.mesh);
                float delay=(swing.offset-root.offset)*5/tau;
                lo=min(lo,delay);hi=max(hi,delay);
                V prev;
                for(int i=0;i<=120;i++){
                    float phase=weights(i/24.f);
                    V base=o.at+p+root.value(phase);
                    V a=base+rot((u.p+swing.value(phase))*node.scale);
                    V b=base+rot((v.p+twig.value(phase))*node.scale);
                    if(i)speed=max(speed,len(b-prev));
                    gap=max(gap,len(a-b));prev=b;
                }
            }
        }
        if(gap>.005f || lo<=0 || count==0 || !(speed>0))return 1;
        printf("%zu,120,%zu,%zu,%.8f,%.4f,%.4f,%.5f\n",j+1,count,count*120,1000*gap,1000*lo,1000*hi,1000*speed);
    }
}
