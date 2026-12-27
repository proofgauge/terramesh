"""Compare the unscaled skeleton with the first release, including sample order.

Each header is instrumented in a temporary directory. Geometry generation is
unchanged. The probes report branch controls, terminal template numbers, XYZ
and heading before the final tree-height adjustment.
"""
import os
import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parents[1]
PROBE=r"""
int main(){
    for(auto id:{"olive","fig","cypress","poplar","acacia","tamarisk","grape"}){
        for(unsigned k:{7,11,17,41,79,109}){
            for(int lod=0;lod<=2;lod++){
                Model model(id,300,5,"summer",k,lod);
                Tree t(model);
                t.generate();
                printf("%s %u %d %zu\n",id,k,lod,model.nodes.size());
                for(auto &n:model.nodes)
                    printf("bud %d %a %a %a %a\n",n.mesh,n.base.x,n.base.y,n.base.z,n.yaw);
            }
        }
    }
}
"""
def report(folder,base):
    path=folder/'src'
    raw=(path/'trees.hpp').read_text().replace('#pragma once','')
    for needle,code in (
        ('        int ns=r0>',r'        for(auto v:a)printf("arm %a %a %a %a %a\n",v.x,v.y,v.z,r0,r1);'),
        ('        roots(rad,rad*(olive?',r'        for(size_t j=1;j<path.size();j++){auto v=path[j];printf("bole %a %a %a\n",v.x,v.y,v.z);}'),
        ('        m.tube(path,rad*1.35f',r'        for(auto v:path)printf("leader %a %a %a\n",v.x,v.y,v.z);'),
        ('            m.tube({p,b,q},width',r'            for(auto v:{p,b,q})printf("crown %a %a %a\n",v.x,v.y,v.z);'),
    ):
        assert raw.count(needle)==1,needle
        raw=raw.replace(needle,code+'\n'+needle)
    cpp=base.with_suffix('.cpp')
    cpp.write_text(raw+PROBE)
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-ffp-contract=off',
                    '-I'+str(path),str(cpp),'-o',str(base)],check=True)
    out=base.with_suffix('.txt')
    with out.open('wb') as f:subprocess.run([base],stdout=f,check=True)
    return out

if __name__=='__main__':
    source=Path(sys.argv[1]).resolve()
    assert source!=HERE
    with TemporaryDirectory() as td:
        v1=report(source,Path(td)/'original')
        v3=report(HERE,Path(td)/'changed')
        from itertools import zip_longest
        stats={}
        with v1.open() as before,v3.open() as after:
            for n,(a,b) in enumerate(zip_longest(before,after)):
                assert a==b,(n,a,b)
                label=a.split()[0]
                stats[label]=stats.get(label,0)+1
        print('identical',stats)
