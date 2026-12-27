#pragma once
#include "mesh.hpp"

// A serrated lamina is built radially around the petiole. Major veins
// terminate in the lobes. Depressions between veins catch grazing light.
void broad(Mesh& m,V p,V d,float width,V col,int lod,string shape,RNG r,bool dense=false){
    bool fig=shape=="fig",vine=shape=="grape",tooth=shape=="thorn",diamond=shape=="poplar";
    bool lobed=fig||vine;
    float L=len(d),twist=r(-.42,.42),tilt=r(-.16,.16),sag=r(.09,.22);
    V e=d/L,b=unit(cross(Z,e)+Z*twist),n=unit(cross(e,b));
    float petiole=lobed?.135f:.285f;
    V center=p+e*(L*petiole)+n*(L*.024f);
    int N=fig?(lod==0?96:lod==1?42:lod==3?39:18):lobed?(lod==0?120:lod==1?44:16):(lod==0?30:lod==1?12:7);
    int K=lod==0?(dense?3:lobed?5:2):1;
    size_t first=m.v.size();
    int s=m.put(center,n,col*1.28f,L*.014f);
    float lower=0,upper=0;
    bool five=hash32(r.seed+1301)%3!=0;
    float ripple=r.angle(),notch=r(.31,.52);
    if(lobed && lod==0)m.stick(p,center,.0015,.0011,col*1.35f,4,LEAF);
    int start=m.v.size();
    for(int k=1;k<=K;k++)for(int j=0;j<N;j++){
        float a=tau*j/N;
        float l=cosf(a),w=sinf(a),t=float(k)/K;
        float q=acosf(clamp(l,-1.f,1.f));
        float lobes=.5f+.5f*cosf(6*a+.16f*sinf(ripple+3*a));
        float length=(l>0?1-petiole:petiole),spread=.55f;
        if(lobed){
            float radius=mix(1-petiole,.417f,smooth(q/2.4f));
            float gap=mix(.17f,notch,smooth((2.25f-q)*2));
            float edge=(1-(fig?gap:gap*.64f)*powf(1-lobes,1.94f));
            radius*=edge*(1+.061f*sinf(9*a+ripple)+.018f*cosf(23*a));
            radius=mix(radius,petiole,smooth((q-2.27f)/.83f));
            length=radius;spread=.88f*radius;
        }
        if(fig){
            // Three or five softly scalloped lobes. A rounded sinus joins the petiole.
            float phi=q+(sin(4*a+ripple)*.023f)*sinf(q);
            float step=five?1.04f:1.22f;
            float arm=phi/step;
            float valley=powf(abs(sinf(arm*pi)),5.f);
            if(!five)valley*=1-smooth((q-1.31f)/.29f);
            float edge=(1-(five?.385f:.34f)*valley);
            float radius=.887f-.256f*smooth(q/2.07f);
            radius*=edge*(1+.025f*sinf(7*a+ripple)+.011f*cosf(17*a+ripple));
            radius=mix(radius,.115f,smooth((q-(five?2.36f:2.22f))/(five?.73f:.88f)));
            length=radius;
            spread=1.04f*radius;
            lobes=1-valley;
        }
        float teeth=1;
        if(diamond)teeth=1/(abs(l)+abs(w)*.94f);
        if(j%2 && lod!=2 && !fig)teeth*=1-(tooth?.079f:vine?.057f:.029f);
        if(tooth)teeth*=1-.18f*l;
        V delta=(e*(l*L*length)+b*(w*width*spread))*teeth;
        float amp=-sag*length+.027f*lobes+.023f*sinf(9*a+ripple)+.012f*sinf(17*a);
        float rise=t*t*amp+t*(w*tilt*.43f+.04f)+.007f*sinf(22*t+ripple)*w*t;
        if(lobed)rise-=.035f*t*abs(w);
        if(fig){
            rise=t*t*(-.125f*length+.033f*lobes+.017f*sinf(a*7+ripple)+.014f*cosf(11*a))
                      +.046f*t*w+.015f*t;
            if(k==K){
                float offset=dot(b,delta);
                lower=min(lower,offset);upper=max(upper,offset);
            }
        }
        V v=center+delta*t+n*(L*rise);
        V normal=unit(n+unit(delta)*(-amp*3*t)+b*(.2f*sinf(a*6)+.07f*cosf(17*a)+.09f*sinf(15*t+a)));
        V tint=col*(.77f+.18f*lobes+.173f*t+.092f*sinf(13*a+3*t)+.052f*cosf(38*a-6*t));
        if(fig){
            normal=unit(n+unit(delta)*(.223f*t)+b*(.095f*sinf(7*a+ripple)+.055f*cosf(a*11)));
            tint=col*(.848f+.16f*lobes+.112f*t+.043f*sinf(24*a+t)+.069f*sinf(33*t-16*a));
        }
        int i=m.put(v,normal,tint,len(v-p)*(fig?.051f:.09f));
        int h=j?i-1:i+N-1;
        if(k==1)m.tri(s,h,i,LEAF);else m.quad(h-N,h,i,i-N,LEAF);
    }
    if(lod==0 && lobed){
        auto vein=[&](int j,int k){
            return k==0?s:start+(k-1)*N+(j+N)%N;
        };
        auto ridge=[&](int a,int b,float w,float light){
            V p0=m.v[a].p,p1=m.v[b].p;
            float f0=m.v[a].flex,f1=m.v[b].flex;
            V side=unit(cross(n,p1-p0))*(L*w);
            V off=n*(L*.0012f),vc=mix(col,rgb(0xdae689),light);
            if(fig && w>.0021f){
                // The primary veins project below the leaf as a raised rib.
                int i=m.put(p0-side*1.45f-off,-n,vc,f0);
                m.put(p0-off*3.1f,-n,mix(vc,rgb(0xdeea97),.56f),f0);
                m.put(p0+side*1.45f-off,-n,vc,f0);
                m.put(p1-side*.92f-off,-n,vc,f1);
                m.put(p1-off*2.25f,-n,mix(vc,rgb(0xdeea97),.46f),f1);
                m.put(p1+side*.92f-off,-n,vc,f1);
                m.quad(i,i+1,i+4,i+3,LEAF);
                m.quad(i+1,i+2,i+5,i+4,LEAF);
            }
            int u=m.put(p0-side+off,n,vc,f0);
            m.put(p1-side*.56f+off,n,vc,f1);m.put(p1+side*.56f+off,n,vc,f1);m.put(p0+side+off,n,vc,f0);
            m.quad(u,u+1,u+2,u+3,LEAF);
        };
        for(int j=-2;j<=2;j++){
            if(fig && !five && abs(j)==2)continue;
            int idx=fig && !five?int(roundf(j*N/5.15f)):j*N/6;
            for(int k=0;k<K;k++){
                ridge(vein(idx,k),vein(idx,k+1),fig?.0081f-.0013f*k:.005f-.00083f*k,fig?.39f-.062f*k:.26f-.035f*k);
                if(k>0 && k<4 && (!fig || k==2))for(int side:{-1,1}){
                    int root=vein(idx,k),off=idx+side*(6-k);
                    ridge(root,vein(off,k+1),.00154f,.13f);
                }
            }
        }
    }
    if(fig){
        if(lod==0){
            // Use the outer edge as the upper lip of the cuticle.
            int top=start+(K-1)*N,bottom=int(m.v.size());
            for(int i=0;i<N;i++){
                auto u=m.v[top+i];m.put(u.p-u.n*.00134f,unit(u.p-center),u.c*.52f,u.flex);
                if(i)m.quad(top+i-1,top+i,bottom+i,bottom+i-1,LEAF);
            }
            m.quad(top+N-1,top,bottom,bottom+N-1,LEAF);
        }
        m.leaves.push_back({first,m.v.size(),p,upper-lower,r(.174f,.188f)});
    }
}
void oliveSpray(Mesh& m,RNG r,int lod,string season,float attitude){
    V tan=rgb(0x7d7044);
    // The paired leaves move with a hanging twig, independently of the parent socket.
    float turn=r(-.148f,.148f);
    V axis=unit(ray(turn)*r(.81,1.1)+Z*(attitude*.46f-.108f));
    float L=r(.29,.44);
    V a=axis*L;
    m.tube({V{},a*.5f+Z*.029f,a},.006,.002,tan,lod==2?3:6);
    float tilt=r.angle();
    V baseColor=mix(rgb(0x364d47),rgb(0x708971),r());
    float crown=mix(.315f,1.54f,smooth((attitude+.69f)/2.09f))*(.83f+.29f*sinf(7*attitude));
    baseColor=baseColor*crown;
    for(int j=0;j<9;j++){
        RNG q{r.seed+unsigned(1927*j)};
        float f=j/9.f+.09f; V p=a*f+Z*(.058f*min(f,1-f));
        float down=(8.f+7.4f*j+q(-.92f,.92f))*pi/180.f;
        V dir=unit(ray(turn+1.18f*sinf(tilt+golden*j))*cosf(down)-Z*sinf(down));
        V d=dir*q(.229f,.339f);
        V offset=q.jitter(.013f)+Z*q(.034f,.065f);
        V col=baseColor*q(.82,1.27)*(.694f+.68f*smooth(f));
        int pairs=10+q.pick(4);
        if(lod==2){
            // Distant shoots merge successive opposite pairs into arched ribbons.
            V s=unit(cross(dir,Z));
            for(int h=0;h<4;h++){
                V root=p+d*(h*.19f)+offset*min(h*.38f,2-h*.38f);
                V v=d*.55f+s*(h%2?.043f:-.043f);
                m.blade(root,v,unit(s+Z*(h%2?-.82f:.48f)),offset*.31f,.034f,col*(.88f+h*.12f),OLIVE,1,.32f);
            }
            m.blade(p,d,unit(cross(dir,s)),offset,.018,col*1.16f,LEAF,1,.3f);
            continue;
        }
        m.tube({p,p+d*.5f+offset,p+d},.0024,.00062,tan,4);
        float ph=q.angle();
        for(int i=0;i<pairs;i++){
            float t=.055f+.92f*(i+.5f)/pairs;
            V node=p+d*t+offset*(2*min(t,1-t));
            V side=unit(cross(dir,abs(dir.x)>.8f?Y:X));
            float angle=ph+i*pi*.5f+q(-.21,.21);
            V rad=side*cosf(angle)+cross(dir,side)*sinf(angle);
            for(int sign:{1,-1}){
                RNG g{q.seed+unsigned(i*825+sign)};
                // Use all opposing pairs at medium LOD, with fewer segments per leaf.
                V heading=unit(V{dir.x,dir.y,0}+V{rad.x,rad.y,0}*(sign*.913f));
                float tilt=(sign*g(19.6f,44.1f)-down*7.36f+g(-4.f,3.7f))*pi/180.f;
                V v=heading*cosf(tilt)+Z*sinf(tilt);
                V mid=unit(cross(Z,v));
                float roll=g(-.667f,.667f);
                V s=unit(mid*cosf(roll)+cross(v,mid)*sinf(roll)),n=unit(cross(v,s));
                float len=g(.0617f,.0657f),width=len*g(.185f,.195f);
                auto first=m.v.size();
                V c=col*g(.78,1.21)*(1+.28f*t);
                m.blade(node,v*len,s,n*g(-.0018,.0043),width,c,OLIVE,lod?2:6,g(-.21,.16),len*.112f,.73f,g(-.17,.17));
                m.leaves.push_back({first,m.v.size(),node,len,len});
            }
            if(season=="spring" && i==3 && q()<.42f){
                V v=Z*.023f+rad*.012f;
                if(lod==0)m.stick(node,node+v,.0009,.0005,tan,3);
                for(int k=0;k<5;k++){
                    V center=node+v*(.4f+k*.15f)+q.disk(.004);
                    if(lod==0)m.oval(center,Z*.0032f,.003,rgb(0xffeeaf),4,2,PETAL);
                }
            }
            if(season=="autumn" && q()<.12f)m.oval(node-Z*.01f,-Z*.014f,.0087,mix(rgb(0x353044),rgb(0x939239),q()),6,4);
        }
    }
}
void broadSpray(Mesh& m,RNG r,int lod,string type,string season,float slope){
    bool fig=type=="fig", vine=type=="grape", pop=type=="poplar";
    int shoots=pop?6:vine?1:fig && season=="summer"?13:2;
    V stem=rgb(fig?0xabaa88:0x776340);
    V color=season=="autumn"?mix(rgb(0xe5b039),rgb(0xa56725),r()):mix(rgb(0x52681e),rgb(0x86a134),r());
    for(int j=0;j<shoots;j++){
        RNG q{r.seed+unsigned(j*1533)};
        bool fill=fig && j>=2;
        V dir=unit(ray(q(-1.55,1.55))+Z*(slope+q(-.68,.65)));
        if(fill)dir=unit(ray(golden*j+q(-.186,.186))+Z*q(-1.03f,.818f));
        if(fill && j>=7)dir=unit(ray(pi+.52f*(j-8.5f)+q(-.32,.32))+Z*q(-.49f,.73f));
        if(fill && j>=11)dir=unit(ray(pi+(j-11.5f)*.57f)+Z*q(.36f,.82f));
        V d=dir*(vine?q(.5,.87):q(.32,.62));
        if(fill)d=dir*(j>=11?q(1.19f,1.376f):j>=7?q(.856f,1.32f):q(.533,.721));
        V bend=Z*q(.01,.10)+q.disk(.08);
        V mid=d*.5f+bend;
        m.tube({{},mid,d},fig?.012f:.005f,.0028,stem,lod==2?3:7);
        if(season=="winter")continue;
        int num=pop?17:vine?10:fill?11:7;
        float a0=q.angle();
        for(int i=0;i<num;i++){
            float t=.18f+.82f*i/(num-1);
            V p=d*t+bend*(2*min(t,1-t));
            RNG g{q.seed+unsigned(431*i)};
            float a=a0+i*golden+g(-.44,.44);
            V v=unit(ray(a)+dir*.55f+Z*g(-.5,.43));
            V pet=unit(v+Z*.65f)*(fig?g(.055,.09):g(.029,.06));
            float L=fig?g(.15,.23):vine?g(.094,.158):g(.06,.088);
            if(fill){
                V end=p+pet;
                V leaf=unit(v+Z*g(-.84,.32));
                if(lod==0)m.stick(p,end,.00166f,.00081f,stem,3);
                else end=p;
                broad(m,end,leaf*L,L*g(.93f,1.07f),color*g(.77,1.19),lod==0?3:2,type,g);
                continue;
            }
            if(lod==2 && i%2 && !fig && !vine)continue;
            if(lod!=2 || fig || vine)m.stick(p,p+pet,.0018,.0008,stem,lod==2?3:4);
            else pet=V{};
            V leaf=unit(v+Z*g(-.66,.19));
            broad(m,p+pet,leaf*L*(lod==2 && pop?1.43f:1),L*g(.78,1.06)*(lod==2 && pop?1.45f:1),color*g(.74,1.2),lod,type,g,fig && season=="summer");
            if(fig && i%3==0 && lod<2){
                bool young=season=="spring";
                float z=young?.62f:1.f;
                V tip=unit(v*.7f-Z*.81f),neck=p+v*(.014f*z)+tip*(.006f*z);
                V peel=young?rgb(0x9eac50):mix(rgb(0x864766),rgb(0xb9bd67),g(.03,.63));
                if(lod==1){
                    m.oval(p+v*(.012f*z)+tip*(.024f*z),tip*(.033f*z),.024f*z,peel,5,3);
                }else{
                    m.stick(p,neck,.004f,.0046f,stem,5);
                    // A pear-shaped receptacle with a recessed pore and shallow vertical ribs.
                    V a=unit(cross(tip,Z)),b=cross(tip,a);
                    float radii[]={.0038,.0081,.0173,.0234,.0225,.0163,.0064,.0021};
                    float pos[]={0,.011,.022,.035,.043,.051,.055,.0539};
                    int N=14;
                    for(int row=0;row<8;row++)for(int k=0;k<N;k++){
                        float phi=k*tau/N;
                        V dir=a*cosf(phi)+b*sinf(phi);
                        float rad=radii[row]*(.987f+.024f*cosf(7*phi));
                        V norm=unit(dir-tip*((radii[min(row+1,7)]-radii[max(0,row-1)])/
                                     (pos[min(row+1,7)]-pos[max(0,row-1)])));
                        V col=mix(peel,rgb(0x9dbe52),.31f*powf(1-row/7.f,3))*(1+.12f*cosf(7*phi));
                        int u=m.put(neck+(dir*rad+tip*pos[row])*z,norm,row==7?rgb(0x7f322b):col);
                        int h=k?u-1:u+N-1;
                        if(row)m.quad(h-N,u-N,u,h,FRUIT);
                    }
                    m.oval(neck+tip*(.053f*z),tip*(.0015f*z),.0024f*z,rgb(0x7d3030),6,3);
                }
            }
            if(vine && lod<2 && i%3==1){
                vector<V> tendril={p};
                for(int k=0;k<26;k++)tendril.push_back(p-v*(k*.006f)+ray(k*.82f)*.011f+Z*(k*.002f));
                m.tube(tendril,.0014,.0005,stem,4);
            }
        }
    }
}
void fineSpray(Mesh& m,RNG r,int lod,string type,string season){
    bool ac=type=="acacia",tamar=type=="tamarisk";
    V woody=rgb(ac?0x59452d:tamar?0x9c523e:0x56553a);
    V tint=ac?mix(rgb(0x5a6324),rgb(0xa3a742),r()):tamar?mix(rgb(0x477860),rgb(0x8ca36b),r()):mix(rgb(0x173d2b),rgb(0x496338),r());
    if(tamar && season=="autumn")tint=rgb(0xcb923c);
    for(int j=0;j<(ac?10:8);j++){
        RNG q{r.seed+unsigned(j*593)};
        float angle=q(-1.99,1.99);
        V e=ray(angle),s=unit(cross(Z,e));
        V d=(e*q(.08,ac?.47:.28)+Z*(tamar?q(-.37,.33):q(.14,ac?.35:.56)));
        V arc=Z*(tamar?.125f:.03f)+q.disk(.06);
        V col=tint*q(.73,1.21);
        if(lod<2)m.tube({{},d*.5f+arc,d},.0034,.00083,woody,4);
        if(tamar && season=="winter"){if(lod==2)m.stick({},d,.003,.001,woody,3);continue;}
        int num=ac?17:19;
        if(lod==2 && !tamar){
            m.blade({},d*1.06f,s,arc,ac?.103:.096,col,SCALE,1);
            m.blade({},d*1.09f,unit(cross(s,d)),arc,.092,col,SCALE,1);
            continue;
        }
        for(int i=0;i<num;i++){
            float t=.09f+.91f*i/(num-1);
            V p=d*t+arc*(2*min(t,1-t));
            RNG g{q.seed+unsigned(i*32)};
            V a=unit(d)*.51f+s*((i%2)?1:-1)+g.jitter(.52);
            V tip=p+unit(a+Z*(ac?.08f:.66f))*g(.07,.16);
            V b=unit(cross(tip-p,Z));
            V cc=col*g(.79,1.18)*(1+.23f*t);
            if(lod==2){
                if(i%3==0)m.blade(p,tip-p,b,Z*.013f,.041f,cc,SCALE,1);
                if(i==0)m.blade({},d,s,arc,.012f,woody,SCALE,1);
                continue;
            }
            if(type=="cypress" && (lod?i%9==0:i%2==0)){
                // Short fan of dense overlapping scale leaves around the inner stem.
                m.blade(p,tip-p,b,Z*.012f,.042f,cc*.81f,SCALE,lod?1:3,.42f,.003f);
                m.blade(p,tip-p,cross(tip-p,b),Z*.014f,.033f,cc*.68f,SCALE,1,.21f,.004f);
            }
            if(lod==1){
                m.blade(p,tip-p,b,Z*.015f,ac?.043f:tamar?.017f:.044f,cc,SCALE,1);continue;
            }
            m.blade(p,tip-p,b,Z*.008f,.0078f,cc,SCALE,3,.36,.006);
            for(int k=0;k<8;k++){
                V z=mix(p,tip,.12f+k*.117f)+Z*(.008f*sinf((.12f+k*.117f)*pi));
                V fwd=unit(tip-p);
                V l=unit(fwd*(ac?.18f:1.5f)+b*(k%2?1:-1)+g.jitter(.3));
                V w=unit(cross(Z,l));
                float L=g(.024,.037);
                // Paired leaflets on the terminal pinnae, scales on conifer tips.
                if(ac && k==7 && j%4==0){
                    m.stick(z,z+l*L,.0006,.0002,cc,3);
                    for(int h=0;h<4;h++)for(float sign:{-1.f,1.f}){
                        V origin=z+l*(L*(.26f+.21f*h)),axis=w*sign*.013f;
                        m.stick(origin,origin+axis,.00032,.00014,cc,3);
                        for(int u=0;u<5;u++)for(float side:{-1.f,1.f})
                            m.blade(origin+axis*(.19f+.2f*u),l*(.004f*side)+axis*.07f,w,{},.001,cc,LEAF,1,.28,.0005);
                    }
                } else {
                    m.blade(z,l*L,w,Z*.003f,ac?.011f:type=="cypress"?.0097f:.0065f,cc,SCALE,2,.38,.003);
                    if(!ac && k==7){
                        for(int h=0;h<11;h++){
                            V a=ray(h*golden)*.0015f;
                            m.blade(z+l*(.0026f*h)+Z*.002f,l*.003f+a,unit(cross(l,a)),{},.0019,cc*1.28f,SCALE,1,.4,.0004);
                        }
                    }
                }
            }
            if(ac && i%6==0){
                for(int sign:{-1,1})m.stick(p,p+unit(s*sign-Z)*.038f,.0017,.00012,rgb(0xcfc398),4);
                if(season=="spring")m.oval(tip,Z*.005,.005,rgb(0xffefb8),5,3,PETAL);
            }
        }
        if(tamar && (season=="summer"||season=="spring") && j%2){
            V pink=mix(rgb(0xe39aa8),rgb(0xffd8d8),q());
            for(int k=0;k<(lod?6:21);k++)m.oval(d+Z*(k*(lod?.01f:.003f))+q.disk(.004),Z*.004f,.004,pink,4,2,PETAL);
        }
    }
}
