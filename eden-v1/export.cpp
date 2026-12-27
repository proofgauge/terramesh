#include "margin.hpp"
template<typename T> void save(ofstream& s,vector<T>& v){
    int k=v.size();
    s.write((const char*)&k,4);
    s.write((const char*)v.data(),k*sizeof(T));
}
int main(){
    for(int dry=0;dry<=1;dry++){
        Landscape a(dry,true);
        ofstream out(dry?"work/outer.raw":"work/inner.raw",ios::binary);
        cout<<a.support.x<<" "<<a.support.y<<" "<<a.support.z<<"\n";
        for(auto m:a.layers){
            save(out,m->v);save(out,m->f);
            cout<<m->v.size()<<" points, "<<m->f.size()<<" faces\n";
        }
    }
}
