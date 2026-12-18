#pragma once
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
using ld=long double;
using pii=pair<int,int>;
using pil=pair<int,ll>;
using pli=pair<ll,int>;
using pll=pair<ll,ll>;
using vvl=vector<vector<ll>>;
using vvvl=vector<vector<vector<ll>>>;
constexpr int inf=1<<30;
constexpr ll INF=1LL<<62;
constexpr ll Inf=1LL<<60;
constexpr int64_t larrge=1000000000000000000; //10**18
constexpr ll MOD=1000000007;  //10**9+7
constexpr ll rMOD=500000004;
constexpr ll mod=998244353; 
constexpr int MAX=510000; 
const ld pi=acos(-1);     //円周率
const vector<int> dx={1,0,-1,0};
const vector<int> dy={0,1,0,-1};
const vector<int> dxx={0,0,1};
const vector<int> dyy={0,1,0};
// A~Z  ->26
#define all(v) v.begin(),v.end()

// MAX
struct Max{
    using S=ll;
    using F=ll;
    static S op(S a,S b) {return max(a,b);}
    static S identity() {return LLONG_MIN;}
};

// MIN
struct Min{
    using S=ll;
    using F=ll;
    static S op(S a,S b) {return min(a,b);}
    static S identity() {return LLONG_MAX;}
};

// SUM
struct Sum{
    using S=ll;
    static S op(S a,S b) {return a+b;}
    static S identity() {return 0;}
};

// XOR
struct Xor{
    using S=ll;
    static S op(S a,S b) {return a^b;}
    static S identity() {return 0;}
    static S apply(S x,ll len) {
        return (len & 1 ? x:0);
    }
};

struct RangeAssignSum{
    using S=ll;
    using F=ll;
    static S identity(){return 0;}
    static F id(){return 0;}
    static S op(S a,S b){return a+b;}
    static S mapping(F f,S x,ll len){return f*len;}
    static F composition(F f,F g){return f;}
};

struct RangeAssignMin{
    using S=ll;
    using F=ll;
    static S op(S a,S b){return min(a,b);}
    static S identity(){return Inf;}
    static F id(){return 0;}
    static S mapping(F f,S x,ll len){return f;}
    static F composition(F f,F g){return f;}
};

struct RangeAssignMax{
    using S=ll;
    using F=ll;
    static S op(S a,S b){return max(a,b);}
    static S identity(){return -Inf;}
    static F id(){return 0;}
    static S mapping(F f,S x,ll len){return f;}
    static F composition(F f,F g){return f;}
};

struct RangeAddSum{
    using S=ll;
    using F=ll;
    static S identity(){return 0;}
    static F id(){return 0;}
    static S op(S a,S b){return a+b;}
    static S mapping(F f,S x,ll len){return x+f*len;}
    static F composition(F f,F g){return f+g;}
};

struct RangeAddMin{
    using S=ll;
    using F=ll;
    static S op(S a,S b){return min(a,b);}
    static S identity(){return Inf;}
    static F id(){return 0;}
    static S mapping(F f,S x,ll len){return x+f;}
    static F composition(F f,F g){return f+g;}
};

struct RangeAddMax{
    using S=ll;
    using F=ll;
    static S op(S a,S b){return max(a,b);}
    static S identity(){return -Inf;}
    static F id(){return 0;}
    static S mapping(F f,S x,ll len){return x+f;}
    static F composition(F f,F g){return f+g;}
};

//　UnionFind
struct UnionFind{
    vector<int> par,sz;
    vector<pii> trr;

    UnionFind(int n){
        par.resize(n);
        sz.resize(n,1);
        iota(all(par),0);
    }

    int root (int x){
        if (par[x]==x) return x;
        return par[x]=root(par[x]);
    }

    void unite(int x,int y){
        auto xx=x;
        auto yy=y;
        x=root(x);
        y=root(y);
        if (x==y) return ;
        trr.push_back({xx,yy});
        if (sz[x]<sz[y]) swap(x,y);
        par[y]=x;
        sz[x]+=sz[y];
    }

    bool same(int x,int y){
        return root(x)==root(y);
    }
};
//　セグ木
/*
indexの操作はupdate->0-index
            query->[a,b) 半開区間
*/
template<class T>
struct SegmentTree {
    using S=typename T::S;
    int n;
    vector<S> tree;
    
    SegmentTree(int N){
        n=1;
        while (n<N) n*=2;
        tree.assign(2*n,T::identity());
    }

    void update(int i,const S& x) {
        i+=n;
        tree[i]=x;
        while (i>1) {
            i/=2;
            tree[i]=T::op(tree[2*i],tree[2*i+1]);
        }
    }

    void add(int i,S k){
        i+=n;
        tree[i]+=k;
        while (i>1){
            i/=2;
            tree[i]=T::op(tree[2*i],tree[2*i+1]);
        }

    }
    S query_sub(int a,int b,int k,int l,int r){
        if (r<=a||b<=l) return T::identity();
        if (a<=l && r<=b) return tree[k];
        int mid=(l+r)/2;
        S vl=query_sub(a,b,2*k,l,mid);
        S vr=query_sub(a,b,2*k+1,mid,r);
        return T::op(vl,vr);
    }

    S query(int a,int b){
        if (a>=b) return T::identity();
        return query_sub(a,b,1,0,n);
    }

    S get(int i){
        return tree[i+n];
    }
    
};

 
//遅延セグ木
template<class T>
struct LazySegmentTree{
    using S=typename T::S;
    using F=typename T::F;
    ll n;
    vector<S> tree;
    vector<F> lazy;
    vector<bool> has_lazy;

    LazySegmentTree(int N){
        n=1;
        while (n<N) n*=2;
        tree.assign(2*n,T::identity());
        lazy.assign(2*n,T::id());
        has_lazy.assign(2*n,false);
    }

    LazySegmentTree(const vector<S>& v){
        int N=(int)v.size();
        n=1;
        while (n<N) n*=2;
        tree.assign(2*n,T::identity());
        lazy.assign(2*n,T::id());
        has_lazy.assign(2*n,false);
        for (int i=0;i<N;i++) tree[n+i]=v[i];
        for (int i=n-1;i>=1;i--) tree[i]=T::op(tree[2*i],tree[2*i+1]);
    }
    /*
    内部更新用！！自分からは触りにいかない
    */
    void apply(int k,int l,int r,const F& x){
        tree[k]=T::mapping(x,tree[k],r-l);
        if (k<n){
            if (has_lazy[k]){
                lazy[k]=T::composition(x,lazy[k]);
            }
            else {
                lazy[k]=x;
                has_lazy[k]=true;
            }
        }
    }

    void eval(int k,int l,int r) {
        if (!has_lazy[k]) return;
        if (k<n) {
            int mid=(l+r)/2;   
            apply(2*k,l,mid,lazy[k]);
            apply(2*k+1,mid,r,lazy[k]);
        }
        lazy[k]=T::id();
        has_lazy[k]=false;
    }

    void update_sub(int a,int b,const F& x,int k,int l,int r){
        if (r<=a || b<=l) return ;
        if (a<=l && r<=b) {
            apply(k,l,r,x);
            return ;
        }
        eval(k,l,r);
        int mid=(l+r)/2;
        update_sub(a,b,x,2*k,l,mid);
        update_sub(a,b,x,2*k+1,mid,r);
        tree[k]= T::op(tree[2*k],tree[2*k+1]);
    }

    void update(int a,int b,const F& x){
        if (a>=b) return ;
        update_sub(a,b,x,1,0,n);
    }

    S query_sub(int a,int b,int k,int l,int r){
        if (r<=a||b<=l) return T::identity();
        if (a<=l&&r<=b) return tree[k];
        eval(k,l,r);
        int mid=(l+r)/2;
        S vl=query_sub(a,b,2*k,l,mid);
        S vr=query_sub(a,b,2*k+1,mid,r);
        return T::op(vl,vr);
    }

    S query(int a,int b){
        if (a>=b) return T::identity();
        return query_sub(a,b,1,0,n);
    }

    S get(int i){
        return query(i,i+1);
    }
    /*
    一点更新用
    */
    void set(int i,const S& f){
        update_set(i,f,1,0,n);
    }

    void update_set(int i,const S& f,int k,int l,int r){
        eval(k,l,r);
        if (r-l==1){
            tree[k]=f;
            return ;
        }
        int mid=(l+r)/2;
        if (i<mid) update_set(i,f,2*k,l,mid);
        else update_set(i,f,2*k+1,mid,r);
        tree[k]=T::op(tree[2*k],tree[2*k+1]);
    }
};

template<int Mod>
struct ModInt{
    int v;
    ModInt(ll x=0){
        x%=Mod;
        if (x<0) x+=Mod;
        v=(int)x;
    }
    int val() const{return v;}

    ModInt& operator+=(const ModInt& a){
        ll x=(ll)v+a.v;
        if (x>=Mod) x-=Mod;
        v=(int)x;
        return *this;
    }

    ModInt& operator-=(const ModInt& a){
        ll x=(ll)v-a.v;
        if (x<0) x+=Mod;
        v=(int)x;
        return *this;
    }

    ModInt& operator*=(const ModInt& a){
        v=(ll)v*a.v%Mod;
        return *this;
    }

    ModInt operator+(const ModInt& a) const {
        return ModInt(*this)+=a;
    }

    ModInt operator-(const ModInt& a) const {
        return ModInt(*this)-=a;
    }

    ModInt operator*(const ModInt& a) const {
        return ModInt(*this)*=a;
    }

    ModInt operator-() const {
        return ModInt(-v);
    }

    ModInt pow(ll n) const {
        assert(n>=0);
        ModInt a=*this,res=1;
        while (n>0){
            if (n&1) res*=a;
            a*=a;
            n>>=1;
        }
        return res;
    }
    // mod p <-=素数のみ
    ModInt inv() const {
        assert(v!=0);
        return pow(Mod-2);
    }

    ModInt& operator/=(const ModInt& a){
        return *this*=a.inv();
    }

    ModInt operator/(const ModInt& a) const {
        return ModInt(*this)/=a;
    }

    friend ostream& operator<<(ostream& os,const ModInt& a){
        return os<<a.v;
    }
};

template<int Mod>
struct Combination{
    using mint=ModInt<Mod>;
    vector<mint> fac,finv,inv;
    Combination(int n=0){
        init(n);
    }

    void init(int n){
        assert(0<=n && n<Mod);
        fac.assign(n+1,1);
        finv.assign(n+1,1);
        inv.assign(n+1,0);
        if (n>=1) inv[1]=1;
        for (int i=1;i<=n;i++){
            fac[i]=fac[i-1]*mint(i);
            if (i>=2) inv[i]=-mint(Mod/i)*inv[Mod%i];
            finv[i]=finv[i-1]*inv[i];
        }
    }

    mint C(int n,int k) const {
        if (n<0 || k<0 || n<k) return 0;
        assert(n<(int)fac.size());
        return fac[n]*finv[k]*finv[n-k];
    }

    mint P(int n,int k) const {
        if (n<0 || k<0 || n<k) return 0;
        assert(n<(int)fac.size());
        return fac[n]*finv[n-k];
    }
};

//Binary Indexed Tree (Fenwick)
struct BIT{
    vector<ll>  bit;
    int n;
    BIT(int N){
        n=N;
        bit.assign(n+1,0);
    }

    ll sum(int i) const {
        ll s=0;
        while (i>0){
            s+=bit[i];
            i-= i & -i;
        }
        return s;
    }

    void add(int i,ll x){
        while(i<=n){
            bit[i]+=x;
            i+= i & -i;
        }
    }
};

//高速累乗mod primary O(log k)
ll fexpo(ll x,ll k,ll p){
    ll a=x;
    a%=p;
    ll cnt=1;
    while (k>0){
        if (k&1) {
            cnt*=a;
            cnt%=p;
        }
        a*=a;
        a%=p;
        k>>=1;
    }
    return cnt;
}

/*
行列の掛け算 A*B mod p 
*/
vector<vector<ll>> mamu(const vector<vector<ll>>& a,const vector<vector<ll>>& b,ll p,int d){
    vector<vector<ll>> cnt(d,vector<ll>(d));
    for (int i=0;i<d;i++){
        for (int j=0;j<d;j++){
            for(int k=0;k<d;k++){
                cnt[i][j]+=((a[i][k]%p)*(b[k][j]%p))%p;
                cnt[i][j]%=p;
            }
        }
    }
    return cnt;
}
/*
高速累乗法行列ver　O(log k) やや行列計算に時間,掛け算の4倍まあでも定数倍
*/
vector<vector<ll>> fexma(vector<vector<ll>> a,ll k,ll p,int d){
    auto x=a;
    vector<vector<ll>> cnt(d,vector<ll>(d));
    for (int i=0;i<d;i++){
        for (int j=0;j<d;j++){
            if (i==j) cnt[i][j]=1;
        }
    }
    while (k>0){
        if (k&1){
            cnt=mamu(cnt,x,p,d);
        }
        x=mamu(x,x,p,d);
        k>>=1;
    }
    return cnt;
}

/*
なんかset<string,cmp>みたいな使い方する　size-priority
*/
struct cmp{
    bool operator()(const string& a,const string& b) const{
        if (a.size()!=b.size()) return a.size()<b.size();
        return a<b;
    }
};

/*
Trie tree 
すべて英小文字対応
すべて計算量は|s| メモリは26*V
*/
struct Trie{
    struct Node{
        array<int,26> nxt;
        ll pass=0;
        ll term=0;
        Node(){
            nxt.fill(-1);
        }
    };
    
    vector<Node> tr;
    
    Trie(){
        tr.emplace_back();
    }

    int id(char c){
        return c-'a';
    }

    ll insert(const string& s){
        int v=0;
        ll res=0;
        tr[v].pass++;
        for (char c:s){
            int x=id(c);
            if (tr[v].nxt[x]==-1){
                int u=tr.size();
                tr[v].nxt[x]=u;
                tr.emplace_back();
            }
            v=tr[v].nxt[x];
            res+=tr[v].pass;
            tr[v].pass++;
        }
        tr[v].term++;
        return res;
    }

    int find_node(const string& s){
        int v=0;
        for (char c:s){
            int x=id(c);
            if (tr[v].nxt[x]==-1) return -1;
            v=tr[v].nxt[x];
        }
        return v;
    }

    ll count(const string& s){
        int v=find_node(s);
        if (v==-1) return 0;
        return tr[v].term;
    }
    /*
    共通接頭辞の数を数える
    */
    ll count_prefix(const string& s){
        int v=find_node(s);
        if (v==-1) return 0;
        return tr[v].pass;
    }

    bool contains(const string& s){
        return count(s)>0;
    }

    bool erase(const string& s){
        int v=0;
        vector<int> path={0};
        for (char c:s){
            int x=id(c);
            if (tr[v].nxt[x]==-1) return false;
            v=tr[v].nxt[x];
            path.push_back(v);
        }
        if (tr[v].term==0) return false;
        tr[v].term--;
        for (int u:path){
            tr[u].pass--;
        }
        return true;
    }

    ll size(){
        return tr[0].pass;
    }

    bool empty(){
        return size()==0;
    }
    /*
    最大の接頭辞の長さを返す
    */
    int max_lcp(const string& s){
        int v=0;
        int res=0;
        for (char c:s){
            int x=id(c);
            if (tr[v].nxt[x]==-1) break;
            v=tr[v].nxt[x];
            if (tr[v].pass==0) break;
            res++;
        }
        return res;
    }
};

using mint=ModInt<mod>;  //mod=998244353
