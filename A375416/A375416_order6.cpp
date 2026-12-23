// Magic tetrad triangle, order 6: reproducible exact enumeration.
// A, B: central hexagon (six unit triangles); C, D: surrounding six.
// 1..36 are each used once; every 2x2 subtriangle sums to 74.
// Canonicalization: A is increasing, each of the three corner pairs is unordered.
// For m=111 only, optionally restrict sum(A)>=56 to eliminate complement symmetry.
// Compile: g++ -O3 -march=native -std=c++17 -pthread A375416_order6.cpp -o magic_triangle
// Example: ./magic_triangle --range 111 141 --jobs 8
// Example: ./magic_triangle --sum 111 --full-111 --save-solutions
// Raw binary files: uint8, row-major, each row 12, 20, or 36 bytes respectively.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifdef _MSC_VER
#include <intrin.h>
#endif
using namespace std;
using U = uint64_t;
namespace fs = std::filesystem;
constexpr U ALL=(1ULL<<36)-1;
U bit[37], allowed[75];
inline U B(int x){return (x>=1&&x<=36)?bit[x]:0;}
inline int pop(U &x){
#ifdef _MSC_VER
 unsigned long i;
 _BitScanForward64(&i,x);
 int a=int(i)+1;
#else
 int a=__builtin_ctzll(x)+1;
#endif
 x&=x-1; return a;
}
inline U xs(U r,int s){return s>=0&&s<75?r&allowed[s]:0;}
inline U take(U r,int y){return r&B(y);}
void init_masks(){
 for(int x=1;x<=36;++x)bit[x]=1ULL<<(x-1);
 for(int s=0;s<75;++s)for(int x=1;x<=36;++x)
   if(s-x>=1&&s-x<=36&&x!=s-x)allowed[s]|=B(x);
}
struct Options {
 int lo=111,hi=141,jobs=1;
 bool full111=false,corners_only=false,save_central=false,save_corners=false,save_solutions=false;
 fs::path outdir="A375416_order6_results";
};
struct Result {
 int m=0; uint64_t n12=0,n20=0,n36=0;
 double seconds=0;
};
class Enumerator {
 const Options &opts;
 uint64_t n12=0,n20=0,n36=0;
 ofstream centralfile,cornerfile,solfile;
 static void write_row(ofstream &file,initializer_list<int> row){
   unsigned char bytes[36]; size_t i=0;
   for(int v:row)bytes[i++]=static_cast<unsigned char>(v);
   file.write(reinterpret_cast<const char*>(bytes),i);
 }
 static void open_output(ofstream &file,const fs::path &path){
   file.exceptions(ios::badbit|ios::failbit);
   file.open(path,ios::binary|ios::trunc);
 }
void complete(U rem,int *A,int *b,int *c,int *d,int bd1,int db1,int bd2,int db2,int xac,int xca,int ac0,int ca0){
 int sb0=74-b[0]-d[0],sa1=74-A[1]-c[1],sa2=74-A[2]-c[2];
 for(U p=xs(rem,sb0);p;){int bd0=pop(p),db0=sb0-bd0; if(!take(rem,db0))continue;
 U r1=rem^B(bd0)^B(db0);
 for(U q=xs(r1,sa1);q;){int ac1=pop(q),ca1=sa1-ac1; if(!take(r1,ca1))continue;
 U r2=r1^B(ac1)^B(ca1); int yac=74-ac1-c[1]-db0,yca=74-ca1-c[1]-bd2;
 if(yac==yca||!take(r2,yac)||!take(r2,yca))continue;
 U r3=r2^B(yac)^B(yca);
 for(U w=xs(r3,sa2);w;){int ac2=pop(w),ca2=sa2-ac2;if(!take(r3,ca2))continue;
 U r4=r3^B(ac2)^B(ca2); int zac=74-ac2-c[2]-db1,zca=74-ca2-c[2]-bd0;
 if(zac==zca||!take(r4,zac)||!take(r4,zca))continue;
 U r6=r4^B(zac)^B(zca); int sx=74-xac-xca,sy=74-yac-yca,sz=74-zac-zca;
 for(U xp=xs(r6,sx);xp;){int x=pop(xp),xx=sx-x;if(x>=xx||!take(r6,xx))continue;
 U r4last=r6^B(x)^B(xx);
 for(U yp=xs(r4last,sy);yp;){int y=pop(yp),yy=sy-y;if(y>=yy||!take(r4last,yy))continue;
 U r2last=r4last^B(y)^B(yy); int z=pop(r2last),zz=pop(r2last); if(z+zz==sz){
      ++n36;
      if(solfile.is_open()) {
          write_row(solfile,{A[0],A[1],A[2],b[0],b[1],b[2],c[0],c[1],c[2],d[0],d[1],d[2],
              bd0,db0,bd1,db1,bd2,db2,ac0,ca0,xac,xca,ac1,ca1,yac,yca,ac2,ca2,zac,zca,x,xx,y,yy,z,zz});
      }
   }
 }
 }
 }
 }
 }
}
void corners(U rem,int*A,int*b,int*c,int*d){
 int sb1=74-b[1]-d[1],sb2=74-b[2]-d[2],sa0=74-A[0]-c[0];
 for(U p=xs(rem,sb1);p;){int bd1=pop(p),db1=sb1-bd1;if(!take(rem,db1))continue; U r1=rem^B(bd1)^B(db1);
 for(U q=xs(r1,sb2);q;){int bd2=pop(q),db2=sb2-bd2;if(!take(r1,db2))continue; U r2=r1^B(bd2)^B(db2);
 for(U w=xs(r2,sa0);w;){int ac0=pop(w),ca0=sa0-ac0;if(!take(r2,ca0))continue; U r3=r2^B(ac0)^B(ca0);
 int xac=74-ac0-c[0]-db2,xca=74-ca0-c[0]-bd1;
 if(xac==xca||!take(r3,xac)||!take(r3,xca))continue; ++n20;
 if(cornerfile.is_open()) write_row(cornerfile,{A[0],A[1],A[2],b[0],b[1],b[2],c[0],c[1],c[2],d[0],d[1],d[2],
       bd1,db1,bd2,db2,ac0,ca0,xac,xca});
 if(!opts.corners_only) complete(r3^B(xac)^B(xca),A,b,c,d,bd1,db1,bd2,db2,xac,xca,ac0,ca0);
 }
 }
 }
}

public:
 explicit Enumerator(const Options &o):opts(o){}
 Result run(int m){
  auto t=chrono::steady_clock::now();
  // An upper/lower bound follows from sum(C,D)=444-3m and 21<=sum(C,D)<=201.
  string prefix="inner_"+to_string(m)+(m==111?(opts.full111?"_full":"_half"):"");
  if(opts.save_central)open_output(centralfile,opts.outdir/(prefix+"_Z.uint8"));
  if(opts.save_corners)open_output(cornerfile,opts.outdir/(prefix+"_Z1.uint8"));
  if(opts.save_solutions&&!opts.corners_only)open_output(solfile,opts.outdir/(prefix+"_Z2.uint8"));
  if(m>=81&&m<=141){
   for(int a0=1;a0<=34;++a0)for(int a1=a0+1;a1<=35;++a1)for(int a2=a1+1;a2<=36;++a2){
    int A[3]={a0,a1,a2},sa=a0+a1+a2,sb=m-sa;
    if(m==111&&!opts.full111&&sa<56)continue;
    U ar=B(a0)|B(a1)|B(a2);
    for(int b0=1;b0<=36;++b0)if(!(ar&B(b0)))for(int b1=1;b1<=36;++b1)if(b1!=b0&&!(ar&B(b1))){
      int b2=sb-b0-b1;
      if(b2<1||b2>36||b2==b0||b2==b1||(ar&B(b2)))continue;
      int b[3]={b0,b1,b2},c[3],d[3]; U used=ar|B(b0)|B(b1)|B(b2);
      bool ok=true;
      for(int i=0;i<3&&ok;++i){
       c[i]=74-A[i]-sb+b[i];d[i]=74-b[i]-sa+A[i];
       U bc=B(c[i]),bd=B(d[i]);
       if(!bc||!bd||bc==bd||(used&(bc|bd)))ok=false;else used|=bc|bd;
      }
      if(!ok)continue;
      ++n12;
      if(centralfile.is_open())write_row(centralfile,{a0,a1,a2,b0,b1,b2,c[0],c[1],c[2],d[0],d[1],d[2]});
      corners(ALL^used,A,b,c,d);
    }
   }
  }
  if(centralfile.is_open())centralfile.close();
  if(cornerfile.is_open())cornerfile.close();
  if(solfile.is_open())solfile.close();
  return {m,n12,n20,n36,chrono::duration<double>(chrono::steady_clock::now()-t).count()};
 }
};
void help(){
 cout<<"Usage: magic_triangle [--sum M | --range LO HI] [--jobs N] [--full-111]\n"
       "       [--corners-only] [--save-central] [--save-corners] [--save-solutions]\n"
       "       [--outdir PATH]\n"
       "Default: m=111, half of complement pairs, one worker, complete count.\n"
       "Output: per-sum Z/Z1/Z2 counts and counts.csv. Raw array files are optional.\n"
       "--full-111 removes ONLY the sum(A)>=56 restriction for m=111.\n"
       "Warning: --save-corners can consume many GB of disk space.\n";
}
int main(int argc,char**argv){
 try{
  Options o;
  for(int i=1;i<argc;++i){
   string arg=argv[i];
   auto value=[&](){if(++i>=argc)throw runtime_error("Missing argument for "+arg);return string(argv[i]);};
   if(arg=="--help"||arg=="-h"){help();return 0;}
   else if(arg=="--sum")o.lo=o.hi=stoi(value());
   else if(arg=="--range"){o.lo=stoi(value());o.hi=stoi(value());}
   else if(arg=="--jobs")o.jobs=stoi(value());
   else if(arg=="--full-111")o.full111=true;
   else if(arg=="--corners-only")o.corners_only=true;
   else if(arg=="--save-central")o.save_central=true;
   else if(arg=="--save-corners")o.save_corners=true;
   else if(arg=="--save-solutions")o.save_solutions=true;
   else if(arg=="--outdir")o.outdir=value();
   else throw runtime_error("Unknown argument: "+arg);
  }
  if(o.lo<0||o.hi>222||o.lo>o.hi||o.jobs<1)throw runtime_error("Invalid range/jobs");
  if(o.corners_only&&o.save_solutions)throw runtime_error("Cannot save solutions in corners-only mode");
  init_masks(); fs::create_directories(o.outdir);
  const int total=o.hi-o.lo+1;
  const int workers=min(o.jobs,total);
  vector<Result> results(total);
  atomic<int> next{0}; atomic<bool> failed{false}; mutex mx; string failure;
  auto start=chrono::steady_clock::now();
  auto work=[&](){
   try{
    while(!failed){
     int i=next.fetch_add(1);if(i>=total)break;
     Enumerator enumerator(o);
     Result r=enumerator.run(o.lo+i);results[i]=r;
     lock_guard<mutex> lock(mx);
     cout<<"m="<<r.m<<" Z="<<r.n12<<" Z1="<<r.n20<<" Z2=";
     if(o.corners_only)cout<<"NA";else cout<<r.n36;
     cout<<" seconds="<<fixed<<setprecision(3)<<r.seconds<<endl;
    }
   }catch(const exception& e){lock_guard<mutex> lock(mx);failure=e.what();failed=true;}
  };
  vector<thread> threads;
  for(int j=0;j<workers;++j)threads.emplace_back(work);
  for(auto &t:threads)t.join();
  if(failed)throw runtime_error(failure);
  // Atomic report: a completed CSV is written only after every requested sum finishes.
  auto path=o.outdir/"counts.csv", temp=o.outdir/"counts.partial.csv";
  ofstream csv;csv.exceptions(ios::badbit|ios::failbit);csv.open(temp);
  csv<<"m,complement_reduced,Z_count,Z1_count,Z2_count,seconds\n";
  uint64_t raw_sum=0;
  for(auto&r:results){
   csv<<r.m<<","<<(r.m==111&&!o.full111?"true":"false")<<","<<r.n12<<","<<r.n20<<",";
   if(!o.corners_only)csv<<r.n36;
   csv<<","<<fixed<<setprecision(6)<<r.seconds<<"\n";raw_sum+=r.n36;
  }
  csv.close();
  if(fs::exists(path))fs::remove(path);
  fs::rename(temp,path);
  cout<<"Total elapsed seconds: "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
  if(!o.corners_only){
   cout<<"Raw Z2 sum over requested m: "<<raw_sum<<endl;
   if(o.lo==111&&o.hi==141){
    uint64_t half_center=o.full111?results[0].n36/2:results[0].n36;
    uint64_t half_count=half_center+raw_sum-results[0].n36;
    cout<<"Complement-reduced count: "<<half_count<<endl;
    cout<<"Including complements: "<<2*half_count<<endl;
    cout<<"a(6) (OEIS A375416): "<<16*half_count<<endl;
   }
  }
  return 0;
 }catch(const exception&e){cerr<<"Error: "<<e.what()<<endl;return 1;}
}
