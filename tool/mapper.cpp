#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <deque>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
using namespace std;

struct Contig { string name, seq; uint32_t start; };
struct Seed { uint32_t hash, pos; bool rev; };
struct Hit { int64_t key; int q; };
struct Candidate { int cid=-1, pos=0, rev=0, votes=0, cost=10000, span=0; };
static vector<Contig> refs;
static vector<uint64_t> index_data;
static int K=17, W=7;
static double insert_mean=250.0, insert_sd=100.0;
static uint8_t code[256];
static uint32_t mix64(uint64_t x) { x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; x ^= x >> 31; return uint32_t(x >> 32); }
static vector<Seed> seeds(const string &s) {
    vector<Seed> out; deque<Seed> dq; uint64_t f=0,r=0,mask=(1ULL<<(2*K))-1; int valid=0; int prev=-1;
    for (int i=0;i<(int)s.size();i++) {
        int b=code[(unsigned char)s[i]]; if (b>3) {f=r=0;valid=0;dq.clear();prev=-1;continue;}
        f=((f<<2)|b)&mask; r=(r>>2)|(uint64_t(3-b)<<(2*(K-1))); valid++;
        if (valid<K) continue;
        int p=i-K+1; bool rv=r<f; uint32_t h=mix64(rv?r:f);
        while (!dq.empty() && dq.back().hash>=h) dq.pop_back(); dq.push_back({h,(uint32_t)p,rv});
        while (!dq.empty() && int(dq.front().pos)<=p-W) dq.pop_front();
        if(valid>=K+W-1 && int(dq.front().pos)!=prev) {out.push_back(dq.front()); prev=dq.front().pos;}
    }
    return out;
}
static string revcomp(const string &s) { string r(s.size(),'N'); static const char* b="TGCA"; for(size_t i=0;i<s.size();++i){int x=code[(unsigned char)s[s.size()-1-i]];r[i]=x<4?b[x]:'N';}return r; }
static void read_ref(const string &path) {
    ifstream f(path); if(!f) throw runtime_error("cannot open reference"); string line; uint64_t offset=0;
    while(getline(f,line)) {if(!line.empty()&&line.back()=='\r')line.pop_back(); if(line.empty())continue; if(line[0]=='>'){ if(!refs.empty())offset+=refs.back().seq.size()+64; if(offset>=0x7fffffffULL)throw runtime_error("reference too long"); string name=line.substr(1); auto p=name.find_first_of(" \t"); if(p!=string::npos)name.resize(p); refs.push_back({name,"",(uint32_t)offset}); } else if(!refs.empty())refs.back().seq+=line; }
}
static void build_index() {
    for(auto &c:refs) {auto v=seeds(c.seq); for(auto s:v) index_data.push_back((uint64_t(s.hash)<<32)|((c.start+s.pos)<<1)|s.rev); }
    sort(index_data.begin(),index_data.end());
    cerr<<"index entries "<<index_data.size()<<"\n";
}
static int contig_of(uint32_t p) { int lo=0,hi=refs.size(); while(lo+1<hi){int m=(lo+hi)/2; if(refs[m].start<=p)lo=m;else hi=m;} return lo; }
static pair<size_t,size_t> lookup(uint32_t h) {uint64_t a=uint64_t(h)<<32; return {lower_bound(index_data.begin(),index_data.end(),a)-index_data.begin(),lower_bound(index_data.begin(),index_data.end(),a+0x100000000ULL)-index_data.begin()};}
struct Read {string name, seq;};
static string quote(const string &s) {string r="'";for(char c:s){if(c=='\'')r+="'\\''";else r+=c;}return r+"'";}
struct Reader {FILE *fp=nullptr; bool pipe=false; char *buf=nullptr; size_t cap=0; Reader(const string &path) { if(path.size()>=3&&path.substr(path.size()-3)==".gz") { string cmd="python3 -c "+quote("import gzip, shutil, sys; f=gzip.open(sys.argv[1], 'rb'); shutil.copyfileobj(f, sys.stdout.buffer, 1048576)")+" "+quote(path); fp=popen(cmd.c_str(),"r");pipe=true;} else fp=fopen(path.c_str(),"r"); if(!fp)throw runtime_error("cannot open reads: "+path); } bool line(string &s) {ssize_t n=getline(&buf,&cap,fp); if(n<0)return false; while(n>0&&(buf[n-1]=='\n'||buf[n-1]=='\r'))n--; s.assign(buf,n);return true;} bool next(Read &r){string a,b,c,d; if(!line(a))return false; if(!line(b)||!line(c)||!line(d))throw runtime_error("truncated FASTQ"); size_t e=a.find_first_of(" \t");r.name=a.substr(1,e==string::npos?string::npos:e-1);r.seq=move(b);return true;} ~Reader(){free(buf);if(fp){if(pipe)pclose(fp);else fclose(fp);}}};

// Edit distance in a small diagonal band; reference window has free end gaps.
static void refine(Candidate &c,const string &q) {
    const string &r=refs[c.cid].seq; int n=q.size(), d=12; int base=max(0,c.pos-d), end=min((int)r.size(),c.pos+n+d); if(base>=end){c.cost=10000;return;}
    int width=end-base; vector<int> prev(width+1,0),cur(width+1,10000),ps(width+1),cs(width+1); for(int j=0;j<=width;j++)ps[j]=j;
    for(int i=1;i<=n;i++) {fill(cur.begin(),cur.end(),10000); int lo=max(1,c.pos-base+i-d-2),hi=min(width,c.pos-base+i+d+2); if(lo==1){cur[0]=i;cs[0]=0;}
      for(int j=lo;j<=hi;j++){int a=prev[j-1]+(q[i-1]!=r[base+j-1]); int b=prev[j]+1; int z=cur[j-1]+1; if(a<=b&&a<=z){cur[j]=a;cs[j]=ps[j-1];}else if(b<=z){cur[j]=b;cs[j]=ps[j];}else{cur[j]=z;cs[j]=cs[j-1];}}
      swap(prev,cur);swap(ps,cs);
    }
    int best=10000,bj=0;for(int j=max(1,c.pos-base+n-d-2);j<=min(width,c.pos-base+n+d+2);j++)if(prev[j]<best){best=prev[j];bj=j;}
    if(best<10000){c.cost=best;c.pos=base+ps[bj];c.span=bj-ps[bj];}
}
static vector<Candidate> short_candidates(const string &seq) {
    int n=seq.size(); vector<Hit> hits; auto ss=seeds(seq); hits.reserve(ss.size()*4);
    for(auto s:ss) {auto [a,b]=lookup(s.hash); if(b-a>400)continue; for(size_t i=a;i<b;i++){uint32_t enc=(uint32_t)index_data[i],gp=enc>>1; int rev=(enc&1)^s.rev; int qp=rev?n-K-s.pos:s.pos; int64_t diag=(int64_t)gp-qp; if(diag>=0) hits.push_back({(int64_t(rev)<<40)|diag,qp});}}
    if(hits.empty())return {};
    sort(hits.begin(),hits.end(),[](const Hit&a,const Hit&b){return a.key<b.key;});
    vector<Candidate> cands; for(size_t i=0;i<hits.size();) {size_t j=i+1;int64_t center=hits[i].key&((1LL<<40)-1);int rev=hits[i].key>>40;while(j<hits.size()&&(hits[j].key>>40)==rev&&(hits[j].key&((1LL<<40)-1))<=center+5)j++; // merge later too
      int votes=j-i; uint32_t gp=uint32_t(hits[(i+j-1)/2].key&((1LL<<40)-1));int cid=contig_of(gp); int pos=int(gp-refs[cid].start);if(pos>=0&&pos<(int)refs[cid].seq.size())cands.push_back({cid,pos,rev,votes,10000,n});i=j; }
    sort(cands.begin(),cands.end(),[](auto&a,auto&b){return a.votes>b.votes;}); if(cands.size()>80)cands.resize(80);
    string rc=revcomp(seq); for(auto &c:cands){const string &q=c.rev?rc:seq;auto &r=refs[c.cid].seq;int cost=0;for(int j=0;j<n;j++){int p=c.pos+j;cost+=(p<0||p>=(int)r.size()||r[p]!=q[j]);}c.cost=cost;}
    // Keep vote and ungapped leaders, then run a banded edit-distance extension.
    vector<Candidate> shortlist; for(int i=0;i<(int)cands.size()&&i<12;i++)shortlist.push_back(cands[i]);
    sort(cands.begin(),cands.end(),[](auto&a,auto&b){return a.cost<b.cost;}); for(int i=0;i<(int)cands.size()&&i<12;i++){auto c=cands[i];bool exists=false;for(auto &x:shortlist)if(x.cid==c.cid&&x.rev==c.rev&&abs(x.pos-c.pos)<8){exists=true;break;}if(!exists)shortlist.push_back(c);}
    for(auto &c:shortlist)refine(c,c.rev?rc:seq);
    sort(shortlist.begin(),shortlist.end(),[](auto&a,auto&b){if(a.cost!=b.cost)return a.cost<b.cost;return a.votes>b.votes;});
    vector<Candidate> result;for(auto c:shortlist){bool exists=false;for(auto &x:result)if(x.cid==c.cid&&x.rev==c.rev&&abs(x.pos-c.pos)<15){exists=true;break;}if(!exists)result.push_back(c);}if(result.size()>16)result.resize(16);return result;
}
static bool plausible(const Candidate &a,const Candidate &b) {if(a.cid!=b.cid||a.rev==b.rev)return false;const Candidate &f=a.rev?b:a,&r=a.rev?a:b;return r.pos>=f.pos-20&&r.pos-f.pos<1300;}
static void rescue(vector<Candidate> &dest,const string &seq,const Candidate &anchor) {
    if(anchor.cid<0||anchor.cost>15)return; int rev=1-anchor.rev; string q=rev?revcomp(seq):seq; const string &r=refs[anchor.cid].seq;
    int lo=max(0,anchor.pos-1300),hi=min((int)r.size(),anchor.pos+1300+(int)seq.size()); if(lo>=hi)return;
    vector<int> starts; for(int off: {0,15,30,45,60,75}) {if(off+12>(int)q.size())continue; string mer=q.substr(off,12); size_t p=r.find(mer,lo); int count=0; while(p!=string::npos && p<(size_t)hi && count++<100){int st=int(p)-off;if(st>=0&&st+(int)q.size()<(int)r.size())starts.push_back(st);p=r.find(mer,p+1);}}
    sort(starts.begin(),starts.end()); vector<Candidate> cs; for(size_t i=0;i<starts.size();){size_t j=i+1;while(j<starts.size()&&starts[j]<=starts[i]+5)j++;Candidate c{anchor.cid,starts[(i+j-1)/2],rev,int(j-i),10000,(int)seq.size()}; if(plausible(c,anchor))cs.push_back(c);i=j;}
    sort(cs.begin(),cs.end(),[](auto&a,auto&b){return a.votes>b.votes;});if(cs.size()>20)cs.resize(20);for(auto &c:cs){refine(c,q);bool found=false;for(auto &x:dest)if(c.cid==x.cid&&c.rev==x.rev&&abs(c.pos-x.pos)<15){found=true;break;}if(!found)dest.push_back(c);}
}
struct Result {Candidate c; int mapq=0; bool mapped=false,proper=false; string cigar;};
static int score_limit(int n){return max(9,n*18/100);}
static Result single_select(vector<Candidate> &v,int n) {Result x;if(v.empty()||v[0].cost>score_limit(n))return x;x.mapped=true;x.c=v[0];int second=v.size()>1?v[1].cost:n;int delta=max(0,second-v[0].cost);x.mapq=min(60,delta*6);if(v[0].votes<=1)x.mapq=min(x.mapq,15);return x;}
static pair<Result,Result> map_pair(const Read &a,const Read &b) {
    auto ca=short_candidates(a.seq),cb=short_candidates(b.seq);
    if(!ca.empty() && (cb.empty()||cb[0].cost>8 || (cb.size()>1&&cb[1].cost-cb[0].cost<3)))rescue(cb,b.seq,ca[0]);
    if(!cb.empty() && (ca.empty()||ca[0].cost>8 || (ca.size()>1&&ca[1].cost-ca[0].cost<3)))rescue(ca,a.seq,cb[0]);
    sort(ca.begin(),ca.end(),[](auto&a,auto&b){return a.cost<b.cost;});sort(cb.begin(),cb.end(),[](auto&a,auto&b){return a.cost<b.cost;});
    Result ra=single_select(ca,a.seq.size()),rb=single_select(cb,b.seq.size());
    double best=1e30,second=1e30; int ai=-1,bi=-1;
    for(int i=0;i<(int)ca.size();i++)for(int j=0;j<(int)cb.size();j++)if(plausible(ca[i],cb[j])&&ca[i].cost<=score_limit(a.seq.size())&&cb[j].cost<=score_limit(b.seq.size())){int dist=abs(ca[i].pos-cb[j].pos);double z=(dist-insert_mean)/insert_sd; double cost=3.0*(ca[i].cost+cb[j].cost)+min(8.0,z*z/2); if(cost<best){second=best;best=cost;ai=i;bi=j;}else if(cost<second)second=cost;}
    if(ai>=0){int solo=(ra.mapped?ra.c.cost:score_limit(a.seq.size()))+(rb.mapped?rb.c.cost:score_limit(b.seq.size())); if(ca[ai].cost+cb[bi].cost<=solo+7){ra.mapped=rb.mapped=true;ra.c=ca[ai];rb.c=cb[bi];ra.proper=rb.proper=true;int q=second>1e20?60:min(60,max(0,int(4.34*(second-best))));int aq=ai==0?(ca.size()>1?max(0,ca[1].cost-ca[0].cost)*6:60):0;int bq=bi==0?(cb.size()>1?max(0,cb[1].cost-cb[0].cost)*6:60):0;ra.mapq=min(60,max(q,aq));rb.mapq=min(60,max(q,bq));}}
    return {ra,rb};
}
static string compact_cigar(const string &c) {
    string out; long long n=0,total=0;char last=0;for(char ch:c){if(ch>='0'&&ch<='9'){n=n*10+ch-'0';continue;}if(ch==last)total+=n;else{if(last){out+=to_string(total);out+=last;}last=ch;total=n;}n=0;}if(last){out+=to_string(total);out+=last;}return out;
}
static string gap_cigar(const string &q,const string &r,int qi,int ri,int n,int m) {
    if(n==0)return m?to_string(m)+"D":""; if(m==0)return to_string(n)+"I";
    if(n>512||m>512||abs(n-m)>80){int v=min(n,m);string s=to_string(v)+"M";if(n>v)s+=to_string(n-v)+"I";if(m>v)s+=to_string(m-v)+"D";return s;}
    int band=abs(n-m)+12;vector<int> prev(m+1,100000),cur(m+1,100000);vector<uint8_t> tr((size_t)(n+1)*(m+1));prev[0]=0;
    for(int j=1;j<=min(m,band);j++){prev[j]=j;tr[j]=2;}
    for(int i=1;i<=n;i++){fill(cur.begin(),cur.end(),100000);if(i<=band){cur[0]=i;tr[(size_t)i*(m+1)]=1;}for(int j=max(1,i-band);j<=min(m,i+band);j++){int a=prev[j-1]+(q[qi+i-1]!=r[ri+j-1]),b=prev[j]+1,d=cur[j-1]+1;uint8_t t;if(a<=b&&a<=d){cur[j]=a;t=0;}else if(b<=d){cur[j]=b;t=1;}else{cur[j]=d;t=2;}tr[(size_t)i*(m+1)+j]=t;}swap(prev,cur);}
    string ops;int i=n,j=m;while(i||j){uint8_t t=tr[(size_t)i*(m+1)+j];if(!i)t=2;else if(!j)t=1;if(t==0){ops+='M';i--;j--;}else if(t==1){ops+='I';i--;}else{ops+='D';j--;}}reverse(ops.begin(),ops.end());string out;for(size_t x=0;x<ops.size();){size_t y=x+1;while(y<ops.size()&&ops[y]==ops[x])y++;out+=to_string(y-x);out+=ops[x];x=y;}return out;
}
struct Anchor {uint32_t gp; int q,rev,cid;};
static Result map_long(const string &seq) {
    int n=seq.size();auto ss=seeds(seq); vector<Anchor> h;h.reserve(ss.size()*3);
    for(auto s:ss){auto [a,b]=lookup(s.hash);if(b-a>80)continue;for(size_t i=a;i<b;i++){uint32_t enc=(uint32_t)index_data[i],gp=enc>>1;int rev=(enc&1)^s.rev;int cid=contig_of(gp);h.push_back({gp,rev?n-K-(int)s.pos:(int)s.pos,rev,cid});}}
    if(h.empty())return {};
    sort(h.begin(),h.end(),[](const Anchor&a,const Anchor&b){if(a.cid!=b.cid)return a.cid<b.cid;if(a.rev!=b.rev)return a.rev<b.rev;return a.gp<b.gp;});
    vector<int> dp(h.size()),first(h.size()),pred(h.size(),-1); int best=0,besti=-1;vector<pair<int,int>> peaks;
    for(int i=0;i<(int)h.size();i++) {dp[i]=K;first[i]=i;int examined=0;for(int j=i-1;j>=0&&examined<100;j--){if(h[j].cid!=h[i].cid||h[j].rev!=h[i].rev)break;int dr=h[i].gp-h[j].gp;if(dr>10000)break;int dq=h[i].q-h[j].q;if(dq<=0||dr==0)continue;examined++;int diff=abs(dr-dq);if(diff>150+max(dr,dq)/6)continue;int gain=min(dq,55)-diff/5-(max(dr,dq)>1000?5:0);int sc=dp[j]+gain;if(sc>dp[i]){dp[i]=sc;first[i]=first[j];pred[i]=j;}}
      if(dp[i]>best){best=dp[i];besti=i;}}
    if(besti<0||best<50)return {};
    auto e=h[besti],st=h[first[besti]];int qspan=e.q-st.q;if(qspan<100&&n>1000)return {};
    double slope=qspan>0?double(e.gp-st.gp)/qspan:1.0; slope=max(0.8,min(1.2,slope));int start=int(st.gp-refs[st.cid].start-st.q*slope);int end=int(e.gp-refs[st.cid].start+(n-e.q)*slope);start=max(0,start);end=min((int)refs[st.cid].seq.size(),end);if(end<=start)return {};
    int second=0;for(int i=0;i<(int)h.size();i++){if(h[i].cid!=e.cid||h[i].rev!=e.rev||abs((int64_t)h[i].gp-(int64_t)e.gp)>n/2+1000)second=max(second,dp[i]);}
    Result out;out.mapped=true;out.c={st.cid,start,st.rev,0,0,end-start};out.mapq=min(60,max(0,(best-second)*60/max(1,best)));
    // Turn the sparse chain into an alignment where it covers most of the read.
    vector<int> chain;for(int i=besti;i>=0;i=pred[i])chain.push_back(i);reverse(chain.begin(),chain.end());
    const string q=st.rev?revcomp(seq):seq; const string &ref=refs[st.cid].seq;vector<Anchor> chosen;
    for(int i:chain){auto a=h[i];int rp=a.gp-refs[a.cid].start;if(a.q<0||a.q+K>n||rp<0||rp+K>(int)ref.size())continue;if(!chosen.empty()&&(a.q<chosen.back().q+K||a.gp<chosen.back().gp+K))continue;if(q.compare(a.q,K,ref,rp,K)==0)chosen.push_back(a);}
    if(chosen.size()>=2&&chosen.back().q+K-chosen.front().q>=n*7/10){auto firsta=chosen.front(),lasta=chosen.back();int rp=firsta.gp-refs[st.cid].start;string cigar;if(firsta.q)cigar=to_string(firsta.q)+"S";cigar+=to_string(K)+"M";for(size_t i=1;i<chosen.size();i++){auto a=chosen[i-1],b=chosen[i];int qs=a.q+K,rs=a.gp-refs[st.cid].start+K;int qgap=b.q-qs,rgap=b.gp-(a.gp+K);cigar+=gap_cigar(q,ref,qs,rs,qgap,rgap);cigar+=to_string(K)+"M";}int tail=n-lasta.q-K;if(tail)cigar+=to_string(tail)+"S";out.c.pos=rp;out.c.span=lasta.gp+K-firsta.gp;out.cigar=compact_cigar(cigar);}
    return out;
}
static string approximate_cigar(int query_len,int ref_len) {
    int match=min(query_len,ref_len); string s=to_string(match)+"M";
    if(query_len>match)s+=to_string(query_len-match)+"I";
    if(ref_len>match)s+=to_string(ref_len-match)+"D";
    return s;
}
static string short_cigar(const Read &r,const Candidate &c) {
    string q=c.rev?revcomp(r.seq):r.seq; const string &ref=refs[c.cid].seq; int n=q.size(),m=c.span,band=abs(n-m)+12;
    if(n==0||m<=0||c.pos<0||c.pos+m>(int)ref.size())return approximate_cigar(n,m);
    vector<int> prev(m+1,100000),cur(m+1,100000); vector<uint8_t> tr((size_t)(n+1)*(m+1),0);
    prev[0]=0;for(int j=1;j<=min(m,band);j++){prev[j]=j;tr[j]=2;}
    for(int i=1;i<=n;i++){fill(cur.begin(),cur.end(),100000);if(i<=band){cur[0]=i;tr[(size_t)i*(m+1)]=1;}for(int j=max(1,i-band);j<=min(m,i+band);j++){int a=prev[j-1]+(q[i-1]!=ref[c.pos+j-1]),b=prev[j]+1,d=cur[j-1]+1;uint8_t t;if(a<=b&&a<=d){cur[j]=a;t=0;}else if(b<=d){cur[j]=b;t=1;}else{cur[j]=d;t=2;}tr[(size_t)i*(m+1)+j]=t;}swap(prev,cur);}
    if(prev[m]>=100000)return approximate_cigar(n,m);
    string ops;ops.reserve(n+m);int i=n,j=m;while(i||j){uint8_t t=tr[(size_t)i*(m+1)+j];if(i==0)t=2;else if(j==0)t=1;if(t==0){ops.push_back('M');i--;j--;}else if(t==1){ops.push_back('I');i--;}else{ops.push_back('D');j--;}}reverse(ops.begin(),ops.end());string cigar;for(size_t x=0;x<ops.size();){size_t y=x+1;while(y<ops.size()&&ops[y]==ops[x])y++;cigar+=to_string(y-x);cigar+=ops[x];x=y;}return cigar;
}
static string sam(const Read &r,const Result &x,int mate,const Result *other=nullptr) {
    int flag=mate?1|(mate==1?64:128):0;if(!x.mapped)flag|=4;if(x.mapped&&x.c.rev)flag|=16;if(x.proper)flag|=2;
    if(mate&&other){if(!other->mapped)flag|=8;else if(other->c.rev)flag|=32;}
    string rname=x.mapped?refs[x.c.cid].name:"*", pos=x.mapped?to_string(x.c.pos+1):"0";
    string cigar=x.mapped?(mate?short_cigar(r,x.c):(x.cigar.empty()?approximate_cigar(r.seq.size(),x.c.span):x.cigar)):"*";
    string rn="*",pn="0",tl="0";
    if(mate&&other&&other->mapped){rn=x.mapped&&x.c.cid==other->c.cid?"=":refs[other->c.cid].name;pn=to_string(other->c.pos+1);
      if(x.mapped&&x.c.cid==other->c.cid){int left=min(x.c.pos,other->c.pos),right=max(x.c.pos+x.c.span,other->c.pos+other->c.span);int t=right-left;if(x.c.pos>other->c.pos||(x.c.pos==other->c.pos&&mate==2))t=-t;tl=to_string(t);}}
    return r.name+"\t"+to_string(flag)+"\t"+rname+"\t"+pos+"\t"+to_string(x.mapped?x.mapq:0)+"\t"+cigar+"\t"+rn+"\t"+pn+"\t"+tl+"\t*\t*\n";
}
int main(int argc,char **argv) {try {if(argc!=5)throw runtime_error("usage: mapper ref.fa manifest.tsv out.sam threads");memset(code,4,sizeof(code));code['A']=code['a']=0;code['C']=code['c']=1;code['G']=code['g']=2;code['T']=code['t']=3;int nt=max(1,atoi(argv[4]));
    ifstream manifest(argv[2]);string line;getline(manifest,line);getline(manifest,line);stringstream ms(line);string sample,tech,files;getline(ms,sample,'\t');getline(ms,tech,'\t');getline(ms,files,'\t');if(!files.empty()&&files.back()=='\r')files.pop_back();if(tech!="illumina"&&tech!="ont"&&tech!="hifi")throw runtime_error("unknown technology");
    string mpath=argv[2];auto slash=mpath.find_last_of('/');string dir=slash==string::npos?".":mpath.substr(0,slash);vector<string> paths;stringstream fs(files);string x;while(getline(fs,x,','))paths.push_back((x.size()&&x[0]=='/')?x:dir+"/"+x);bool paired=tech=="illumina";if(paths.size()!=(paired?2:1))throw runtime_error("invalid manifest files");
    if(!paired){K=15;W=10;} read_ref(argv[1]);build_index();Reader in1(paths[0]);unique_ptr<Reader> in2;if(paired)in2.reset(new Reader(paths[1]));FILE *out=fopen(argv[3],"w");if(!out)throw runtime_error("cannot open output");setvbuf(out,nullptr,_IOFBF,1<<20);
    const int batch=paired?4096:512; int worker_count=max(1,nt-(paired?2:1)); long long count=0;while(true){vector<Read> a,b; a.reserve(batch);b.reserve(batch);Read r,s;while((int)a.size()<batch&&in1.next(r)){a.push_back(move(r));if(paired){if(!in2->next(s))throw runtime_error("mate file truncated");b.push_back(move(s));}}if(a.empty())break;vector<string> outputs(a.size()); vector<int> inserts(a.size(),-1); atomic<int> next{0};vector<thread> workers;for(int t=0;t<worker_count;t++)workers.emplace_back([&](){for(;;){int i=next.fetch_add(1);if(i>=(int)a.size())break;if(paired){auto res=map_pair(a[i],b[i]);outputs[i]=sam(a[i],res.first,1,&res.second)+sam(b[i],res.second,2,&res.first); if(res.first.proper && res.first.mapq>=30 && res.second.mapq>=30 && res.first.c.cost<8 && res.second.c.cost<8)inserts[i]=abs(res.first.c.pos-res.second.c.pos);}else outputs[i]=sam(a[i],map_long(a[i].seq),0);}});for(auto &w:workers)w.join(); if(paired && count<32768){vector<int> iv;for(int v:inserts)if(v>=0)iv.push_back(v); if(iv.size()>100){sort(iv.begin(),iv.end());double mean=0,vs=0;int low=iv.size()/50,high=iv.size()-low;for(int i=low;i<high;i++)mean+=iv[i];mean/=high-low;for(int i=low;i<high;i++)vs+=(iv[i]-mean)*(iv[i]-mean); insert_mean=mean;insert_sd=max(30.0,sqrt(vs/(high-low))*1.1);}} for(auto &o:outputs)fwrite(o.data(),1,o.size(),out);count+=a.size();if(count%262144==0)cerr<<"reads processed "<<count<<"\n";}if(fclose(out))throw runtime_error("output write failed");cerr<<"processed "<<count<<(paired?" pairs":" reads")<<"\n";return 0;
 }catch(const exception &e){cerr<<"mapper: "<<e.what()<<"\n";return 1;}}
