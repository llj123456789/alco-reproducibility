#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_set>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

struct Chain {
    vector<pair<int,int>> p;
    vector<int> cap;
    int area=0;
};

static int mod(long long x,int m){x%=m; if(x<0)x+=m; return int(x);}

static vector<pair<int,int>> split_chain(int n,int u,int v,int k){
    int sx=max(0,u-k), sy=max(0,v-(n-k));
    vector<pair<int,int>> c;
    for(int i=1;i<=n;++i)
        c.push_back({i+(i>k?sx:0), n+1-i+(i<=k?sy:0)});
    return c;
}

static void choose_rec(int hi,int n,int at,vector<int>&cur,vector<vector<int>>&out){
    if((int)cur.size()==n){out.push_back(cur);return;}
    int left=n-(int)cur.size();
    for(int x=at;x<=hi-left+1;++x){cur.push_back(x);choose_rec(hi,n,x+1,cur,out);cur.pop_back();}
}

static vector<vector<int>> choose(int hi,int n){
    vector<vector<int>> out; vector<int> cur;
    if(n<=hi) choose_rec(hi,n,1,cur,out);
    return out;
}

static vector<Chain> chains(int A,int B,int n,int u,int v,int k,
                            vector<pair<int,int>> const&lower,int maxarea){
    vector<Chain> out;
    auto xs=choose(A-1,n), ys=choose(B-1,n);
    for(auto const& xv:xs) for(auto const& ya:ys){
        Chain c; c.p.resize(n); bool ok=true;
        for(int i=0;i<n;++i){
            int y=ya[n-1-i];
            if(xv[i]<lower[i].first || y<lower[i].second){ok=false;break;}
            if((i<k)!=(xv[i]<=u)){ok=false;break;}
            if(xv[i]<=u && y<=v){ok=false;break;}
            c.p[i]={xv[i],y};
        }
        if(!ok)continue;
        c.cap.assign(A,B);
        for(int x=0;x<A;++x){
            for(auto [gx,gy]:c.p) if(gx<=x)c.cap[x]=min(c.cap[x],gy);
            c.area+=c.cap[x];
        }
        if(c.area<=maxarea)out.push_back(move(c));
    }
    sort(out.begin(),out.end(),[](Chain const&a,Chain const&b){return a.area<b.area;});
    return out;
}

static int volume(int X,int Y,int Z,Chain const&xy,Chain const&xz,Chain const&yz,
                  int u,int v,int w,vector<array<int,3>>*points=nullptr){
    int ans=0;
    if(points)points->clear();
    for(int x=0;x<X;++x)for(int y=0;y<xy.cap[x];++y){
        int top=min(xz.cap[x],yz.cap[y]);
        if(x>=u&&y>=v)top=min(top,w);
        ans+=top;
        if(points)for(int z=0;z<top;++z)points->push_back({x,y,z});
    }
    return ans;
}

static string key_of(int X,int Y,int Z,Chain const&xy,Chain const&xz,Chain const&yz){
    ostringstream s;s<<X<<','<<Y<<','<<Z<<';';
    for(auto [x,y]:xy.p)s<<x<<','<<y<<';';s<<'|';
    for(auto [x,z]:xz.p)s<<x<<','<<z<<';';s<<'|';
    for(auto [y,z]:yz.p)s<<y<<','<<z<<';';
    return s.str();
}

static unordered_map<string,vector<array<int,3>>> triple_cache;

static long long det_full_pair(int u,int v,int w,pair<int,int> A,int h,
                               pair<int,int> B,int k){
    return 1LL*u*(-A.second*k+h*B.second)
         - 1LL*v*(-A.first*k+h*B.first)
         + 1LL*w*(A.first*B.second-A.second*B.first);
}

static bool determinant_dfs(vector<pair<int,int>>const&g,int Z,int m,
                            int u,int v,int w,vector<int>&hs,vector<int>&used,
                            int mode){
    int i=(int)hs.size();if(i==(int)g.size())return true;
    for(int h=1;h<Z;++h)if(!used[h]){
        bool ok=true;
        for(int j=0;j<i;++j){
            long long d=det_full_pair(u,v,w,g[j],hs[j],g[i],h);
            bool admissible=mode==0 ? !mod(d,m) : (mode==1 ? (d==0 || llabs(d)>=m) : d==0);
            if(!admissible){ok=false;break;}
        }
        if(ok){used[h]=1;hs.push_back(h);if(determinant_dfs(g,Z,m,u,v,w,hs,used,mode))return true;hs.pop_back();used[h]=0;}
    }
    return false;
}

static bool determinant_possible(vector<pair<int,int>>const&g,int Z,int m,
                                 int u,int v,int w){
    vector<int>hs,used(Z);return determinant_dfs(g,Z,m,u,v,w,hs,used,0);
}

static bool no_short_determinant(vector<pair<int,int>>const&g,int Z,int m,
                                 int u,int v,int w){
    vector<int>hs,used(Z);return determinant_dfs(g,Z,m,u,v,w,hs,used,1);
}

static bool all_zero_determinants(vector<pair<int,int>>const&g,int Z,int m,
                                  int u,int v,int w){
    vector<int>hs,used(Z);return determinant_dfs(g,Z,m,u,v,w,hs,used,2);
}

static void determinant_assignment_dfs(vector<pair<int,int>>const&g,int Z,int m,
                                       int u,int v,int w,vector<int>&hs,
                                       vector<int>&used,int mode,
                                       vector<vector<int>>&out){
    int i=(int)hs.size();
    if(i==(int)g.size()){out.push_back(hs);return;}
    for(int h=1;h<Z;++h)if(!used[h]){
        bool ok=true;
        for(int j=0;j<i;++j){
            long long d=det_full_pair(u,v,w,g[j],hs[j],g[i],h);
            bool admissible=mode==0 ? !mod(d,m) : (d==0 || llabs(d)>=m);
            if(!admissible){ok=false;break;}
        }
        if(ok){
            used[h]=1;hs.push_back(h);
            determinant_assignment_dfs(g,Z,m,u,v,w,hs,used,mode,out);
            hs.pop_back();used[h]=0;
        }
    }
}

static vector<vector<int>> determinant_assignments(vector<pair<int,int>>const&g,
                                                    int Z,int m,int u,int v,int w,
                                                    int mode){
    vector<int>hs,used(Z);vector<vector<int>>out;
    determinant_assignment_dfs(g,Z,m,u,v,w,hs,used,mode,out);
    return out;
}

static vector<array<int,3>> const& admissible_triples(int m,int X,int Y,int Z,
                                                     int u,int v,int w){
    string key=to_string(m)+","+to_string(X)+","+to_string(Y)+","+to_string(Z)+","+
               to_string(u)+","+to_string(v)+","+to_string(w);
    auto [it,inserted]=triple_cache.emplace(key,vector<array<int,3>>{});
    if(!inserted)return it->second;
    auto &out=it->second; vector<int> mark(m);
    for(int p=1;p<m;++p){
        fill(mark.begin(),mark.end(),0);bool ok=true;
        for(int i=1;i<X;++i){int t=mod(1LL*i*p,m);if(!t||mark[t]){ok=false;break;}mark[t]=1;}if(!ok)continue;
        for(int q=1;q<m;++q){
            if(q==p)continue;fill(mark.begin(),mark.end(),0);ok=true;
            for(int i=1;i<Y;++i){int t=mod(1LL*i*q,m);if(!t||mark[t]){ok=false;break;}mark[t]=1;}if(!ok)continue;
            for(int r=1;r<m;++r){
                if(r==p||r==q||gcd(gcd(gcd(p,q),r),m)!=1||mod(1LL*u*p+1LL*v*q+1LL*w*r,m))continue;
                fill(mark.begin(),mark.end(),0);ok=true;
                for(int i=1;i<Z;++i){int t=mod(1LL*i*r,m);if(!t||mark[t]){ok=false;break;}mark[t]=1;}
                if(ok)out.push_back({p,q,r});
            }
        }
    }
    return out;
}

static int label_stage(vector<array<int,3>>const&D,int X,int Y,int Z,
                      Chain const&xy,Chain const&xz,Chain const&yz,
                      int u,int v,int w,array<int,3>*wit=nullptr){
    int m=(int)D.size();
    vector<int> purex(m),purey(m),purez(m),seen(m);
    int best=admissible_triples(m,X,Y,Z,u,v,w).empty()?0:1;
    for(auto [p,q,r]:admissible_triples(m,X,Y,Z,u,v,w)){
                bool ok=true;
                fill(purex.begin(),purex.end(),0);for(int i=1;i<X;++i)purex[mod(1LL*i*p,m)]=1;
                fill(purey.begin(),purey.end(),0);for(int i=1;i<Y;++i)purey[mod(1LL*i*q,m)]=1;
                fill(purez.begin(),purez.end(),0);for(int i=1;i<Z;++i)purez[mod(1LL*i*r,m)]=1;
                vector<int> local(m);
                for(auto [x,y]:xy.p){int t=mod(1LL*x*p+1LL*y*q,m);if(!purez[t]||local[t]){ok=false;break;}local[t]=1;}
                if(!ok)continue;best=max(best,2);fill(local.begin(),local.end(),0);
                for(auto [x,z]:xz.p){int t=mod(1LL*x*p+1LL*z*r,m);if(!purey[t]||local[t]){ok=false;break;}local[t]=1;}
                if(!ok)continue;best=max(best,3);fill(local.begin(),local.end(),0);
                for(auto [y,z]:yz.p){int t=mod(1LL*y*q+1LL*z*r,m);if(!purex[t]||local[t]){ok=false;break;}local[t]=1;}
                if(!ok)continue;best=max(best,4);
                fill(seen.begin(),seen.end(),0);
                for(auto t:D){int h=mod(1LL*t[0]*p+1LL*t[1]*q+1LL*t[2]*r,m);if(seen[h]){ok=false;break;}seen[h]=1;}
                if(ok){if(wit)*wit={p,q,r};return 5;}
    }
    return best;
}

int main(int argc,char**argv){
    if(argc<7){cerr<<"usage: a b c u v w [verbose]\n";return 2;}
    int a=atoi(argv[1]),b=atoi(argv[2]),c=atoi(argv[3]);
    int u=atoi(argv[4]),v=atoi(argv[5]),w=atoi(argv[6]);
    int s=a+b+c,T=((s+2)*(s+2)+3)/4,M=max({a,b,c});
    unordered_set<string> done,boundary_done;
    long long candidates=0,labelled=0;array<long long,6> stages{};long long detpass=0,shortpass=0,zeropass=0,boundaryrecords=0;
    long long max_pair_det=0,min_m_minus_maxdet=(1LL<<60);
    for(int ka=0;ka<=a;++ka)for(int kb=0;kb<=b;++kb)for(int kc=0;kc<=c;++kc){
        auto lxy=split_chain(a,u,v,ka),lxz=split_chain(b,u,w,kb),lyz=split_chain(c,v,w,kc);
        int X0=max(M,u),Y0=max(M,v),Z0=max(M,w);
        for(auto [x,y]:lxy){X0=max(X0,x);Y0=max(Y0,y);}for(auto [x,z]:lxz){X0=max(X0,x);Z0=max(Z0,z);}for(auto [y,z]:lyz){Y0=max(Y0,y);Z0=max(Z0,z);}
        ++X0;++Y0;++Z0;
        auto make_lower=[](int A,int B,vector<pair<int,int>>const&p){Chain c;c.p=p;c.cap.assign(A,B);for(int x=0;x<A;++x){for(auto[g,h]:p)if(g<=x)c.cap[x]=min(c.cap[x],h);c.area+=c.cap[x];}return c;};
        auto cxy=make_lower(X0,Y0,lxy),cxz=make_lower(X0,Z0,lxz),cyz=make_lower(Y0,Z0,lyz);
        int V0=volume(X0,Y0,Z0,cxy,cxz,cyz,u,v,w);
        if(V0>=T)continue;int budget=T-1-V0;
        for(int X=X0;X<=X0+budget;++X)for(int Y=Y0;Y<=Y0+budget;++Y)for(int Z=Z0;Z<=Z0+budget;++Z){
            auto XY=chains(X,Y,a,u,v,ka,lxy,cxy.area+budget);
            auto XZ=chains(X,Z,b,u,w,kb,lxz,cxz.area+budget);
            auto YZ=chains(Y,Z,c,v,w,kc,lyz,cyz.area+budget);
            if(XY.empty()||XZ.empty()||YZ.empty())continue;
            for(auto const&xy:XY)for(auto const&xz:XZ)for(auto const&yz:YZ){
                int m=volume(X,Y,Z,xy,xz,yz,u,v,w);
                if(m>=T)continue;
                string key=key_of(X,Y,Z,xy,xz,yz);if(!done.insert(key).second)continue;
                ++candidates;vector<array<int,3>>D;volume(X,Y,Z,xy,xz,yz,u,v,w,&D);
                string bkey=to_string(m)+","+to_string(Z)+";";for(auto [gx,gy]:xy.p)bkey+=to_string(gx)+","+to_string(gy)+";";
                bool dp=determinant_possible(xy.p,Z,m,u,v,w);
                if(boundary_done.insert(bkey).second){
                    ++boundaryrecords;
                    if(argc>7)cout<<"BRECORD "<<bkey<<"\n";
                    if(dp){++detpass;cout<<"DETPASS m="<<m<<" axes="<<X<<','<<Y<<','<<Z<<" key="<<key<<"\n";}
                    if(no_short_determinant(xy.p,Z,m,u,v,w)){
                        ++shortpass;
                        if(argc>7){
                            auto assignments=determinant_assignments(xy.p,Z,m,u,v,w,1);
                            cout<<"SHORTPASS "<<bkey<<" assignments=";
                            for(size_t ai=0;ai<assignments.size();++ai){
                                if(ai)cout<<'|';cout<<'(';
                                for(size_t hi=0;hi<assignments[ai].size();++hi)
                                    cout<<(hi?",":"")<<assignments[ai][hi];
                                cout<<')';
                            }
                            cout<<"\n";
                            auto congruent=determinant_assignments(xy.p,Z,m,u,v,w,0);
                            cout<<"CONGRUENT "<<bkey<<" assignments=";
                            if(congruent.empty())cout<<"none";
                            for(size_t ai=0;ai<congruent.size();++ai){
                                if(ai)cout<<'|';cout<<'(';
                                for(size_t hi=0;hi<congruent[ai].size();++hi)
                                    cout<<(hi?",":"")<<congruent[ai][hi];
                                cout<<')';
                            }
                            cout<<"\n";
                        }
                    }
                    if(all_zero_determinants(xy.p,Z,m,u,v,w))++zeropass;
                    if(a==2){
                        long long md=0;
                        for(int h=1;h<Z;++h)for(int k=1;k<Z;++k)if(h!=k)
                            md=max(md,llabs(det_full_pair(u,v,w,xy.p[0],h,xy.p[1],k)));
                        max_pair_det=max(max_pair_det,md);min_m_minus_maxdet=min(min_m_minus_maxdet,1LL*m-md);
                    }
                }
                array<int,3>witness{};
                int stage=label_stage(D,X,Y,Z,xy,xz,yz,u,v,w,&witness);++stages[stage];
                if(stage==5){
                    ++labelled;
                    cout<<"SURVIVOR m="<<m<<" axes="<<X<<','<<Y<<','<<Z<<" pqr="<<witness[0]<<','<<witness[1]<<','<<witness[2]<<" key="<<key<<"\n";
                }
            }
        }
    }
    cout<<"PROFILE "<<a<<','<<b<<','<<c<<" f="<<u<<','<<v<<','<<w<<" T="<<T
        <<" shapes="<<candidates<<" boundaryrecords="<<boundaryrecords<<" zeropass="<<zeropass<<" shortpass="<<shortpass<<" detpass="<<detpass<<" stages=";
    for(int i=0;i<6;++i)cout<<(i?",":"")<<stages[i];
    cout<<" labelled="<<labelled;
    if(a==2)cout<<" maxdet="<<max_pair_det<<" min(m-maxdet)="<<min_m_minus_maxdet;
    cout<<"\n";
}
