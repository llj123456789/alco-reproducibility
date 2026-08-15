#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using i64 = long long;

static int md(i64 x, int m) { x %= m; return x < 0 ? int(x + m) : int(x); }

static i64 egcd(i64 a, i64 b, i64 &x, i64 &y) {
    if (!b) { x=1; y=0; return a; }
    i64 u,v,g=egcd(b,a%b,u,v); x=v; y=u-(a/b)*v; return g;
}

static int inverse(int a,int m) {
    i64 x,y; i64 g=egcd(a,m,x,y); if(g!=1)return -1; return md(x,m);
}

static std::vector<int> solve3(int rhs,int m) {
    int g=std::gcd(3,m); if(rhs%g)return {};
    int mm=m/g, base=md(1LL*inverse(3/g,mm)*(rhs/g),mm);
    std::vector<int> ans; for(int j=0;j<g;++j)ans.push_back(base+j*mm); return ans;
}

static bool pure_map(int step,int length,int m,std::vector<int>&where) {
    where.assign(m,-1);
    for(int t=0;t<length;++t){int h=md(1LL*t*step,m);if(where[h]>=0)return false;where[h]=t;}
    return true;
}

static bool diagonal_normals(int c,int s1,int s2,int normal,int N,int m) {
    std::vector<int> where; if(!pure_map(normal,N,m,where))return false;
    std::vector<unsigned char> used(N,0);
    for(int i=1;i<=c;++i){
        int h=md(1LL*i*s1+1LL*(c+1-i)*s2,m),t=where[h];
        if(t<0||used[t])return false; used[t]=1;
    }
    return true;
}

static bool bijective_standard(int c,int X,int Y,int Z,int p,int q,int r,int m) {
    std::vector<unsigned char> seen(m,0);int count=0;
    for(int x=0;x<X;++x)for(int y=0;y<Y;++y){
        if(x&&y&&(x+y>=3))continue;
        for(int z=0;z<Z;++z){
            if(x&&z&&x+z>=c+1)continue;
            if(y&&z&&y+z>=c+1)continue;
            int h=md(1LL*x*p+1LL*y*q+1LL*z*r,m);
            if(seen[h])return false;seen[h]=1;++count;
        }
    }
    return count==m;
}

int main(int argc,char**argv){
    int limit=argc>1?std::atoi(argv[1]):200; long long candidates=0,plane_survivors=0,fills=0;
    for(int c=2;c<=limit;++c){
        for(int ext=0;ext<4;++ext){
            int X=c+1+(ext==1),Y=c+1+(ext==2),Z=c+1+(ext==3);
            int m=c*c+3*c+1+(ext!=0);
            for(int d=1;d<=3;++d){
                if(std::gcd(d,m)!=d)continue;int r=d;
                std::vector<int> rwhere;if(!pure_map(r,Z,m,rwhere))continue;
                for(int alpha=0;alpha<Z;++alpha)for(int beta=0;beta<Z;++beta){
                    if(alpha==beta)continue;
                    int arhs=md(1LL*(2*beta-alpha)*r,m);
                    int brhs=md(1LL*(2*alpha-beta)*r,m);
                    for(int p:solve3(arhs,m))for(int q:solve3(brhs,m)){
                        if(!p||!q||p==q||p==r||q==r)continue;
                        if(std::gcd(std::gcd(std::gcd(p,q),r),m)!=1)continue;
                        if(md(1LL*p+2LL*q-1LL*alpha*r,m))continue;
                        if(md(2LL*p+q-1LL*beta*r,m))continue;
                        ++candidates;
                        if(!diagonal_normals(c,p,r,q,Y,m))continue;
                        if(!diagonal_normals(c,q,r,p,X,m))continue;
                        ++plane_survivors;
                        if(bijective_standard(c,X,Y,Z,p,q,r,m)){
                            ++fills;std::cout<<"FILL c="<<c<<" ext="<<ext<<" m="<<m
                                           <<" pqr="<<p<<","<<q<<","<<r<<"\n";
                        }
                    }
                }
            }
        }
        if(c%25==0||c==limit)std::cout<<"checked="<<c<<" candidates="<<candidates
            <<" plane-survivors="<<plane_survivors<<" fills="<<fills<<"\n";
    }
    return fills?1:0;
}
