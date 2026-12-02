// Exact sampled nearest neighbor and raster query, without fast-math.
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>
#include <cstring>
struct Node { int lo, hi, left=-1, right=-1, axis; double split; };
struct Tree {
  std::vector<double> xy;
  std::vector<int> ids;
  std::vector<Node> nodes;
  int build(int lo,int hi) {
    int at=nodes.size(); nodes.push_back({lo,hi});
    if(hi-lo<=12) return at;
    double minx=INFINITY,maxx=-INFINITY,miny=INFINITY,maxy=-INFINITY;
    for(int j=lo;j<hi;++j){int i=ids[j];minx=std::min(minx,xy[2*i]);maxx=std::max(maxx,xy[2*i]);miny=std::min(miny,xy[2*i+1]);maxy=std::max(maxy,xy[2*i+1]);}
    int axis=(maxy-miny>maxx-minx),mid=(lo+hi)/2;
    std::nth_element(ids.begin()+lo,ids.begin()+mid,ids.begin()+hi,[&](int a,int b){return xy[2*a+axis]<xy[2*b+axis] || (xy[2*a+axis]==xy[2*b+axis] && a<b);});
    nodes[at].axis=axis;nodes[at].split=xy[2*ids[mid]+axis];
    int l=build(lo,mid),r=build(mid,hi);nodes[at].left=l;nodes[at].right=r;return at;
  }
  Tree(const double* p,int n):xy(p,p+2*n),ids(n){std::iota(ids.begin(),ids.end(),0);build(0,n);}
  static double tolerance(double d){return 1e-11*(1.+d);}
  void query(int node,double x,double y,int& best,double& d,bool& tie) const {
    const Node& n=nodes[node];
    if(n.left<0){
      for(int j=n.lo;j<n.hi;++j){int i=ids[j];double dx=x-xy[2*i],dy=y-xy[2*i+1],q=dx*dx+dy*dy;
        if(best<0){best=i;d=q;tie=false;}
        else if(q<d){tie=(d-q<=tolerance(q));d=q;best=i;}
        else if(q-d<=tolerance(d))tie=true;
      }return;
    }
    double delta=(n.axis?y:x)-n.split;
    int first=delta<0?n.left:n.right,second=delta<0?n.right:n.left;
    query(first,x,y,best,d,tie);
    if(delta*delta<=d+tolerance(d))query(second,x,y,best,d,tie);
  }
};
extern "C" {
void* geometry_create(const double* xy,int n){try{if(n<1)return nullptr;return new Tree(xy,n);}catch(...){return nullptr;}}
void geometry_destroy(void* ptr){delete static_cast<Tree*>(ptr);}
void geometry_integrate(const double* starts,const double* steering,int n,double lf,double lr,double* out){
 for(int i=0;i<n;++i){double x[9];std::memcpy(x,starts+9*i,9*sizeof(double));double begin=x[6];
  for(int j=0;j<5;++j){double delta=begin+(steering[i]-begin)*(j+1)/5;
   double beta=std::atan(lr/(lf+lr)*std::tan(delta));
   double turn=std::cos(beta)*std::tan(delta)/(lf+lr),direction=x[2]+beta+.01*turn;
   x[0]+=.02*std::cos(direction);x[1]+=.02*std::sin(direction);x[2]+=.02*turn;x[6]=delta;
   std::memcpy(out+(i*5+j)*9,x,9*sizeof(double));
  }
 }
}
// points: [poses, discs, 2], progress [poses], result [poses,2], fallback [poses].
void geometry_eval(void* ptr,const double* points,const double* progress,int poses,int discs,
                   const double* samples,double length,const double* grid,int size,
                   double originx,double originy,double yaw,double axis0,double res,double radius,
                   double* result,unsigned char* fallback){
 const Tree& tree=*static_cast<Tree*>(ptr);double c=std::cos(yaw),s=std::sin(yaw),padding=res*std::sqrt(2.);
 for(int p=0;p<poses;++p){double clear=INFINITY,dist=0.;bool bad=false;
   for(int j=0;j<discs;++j){const double* q=points+2*(p*discs+j);double x=q[0],y=q[1];
     if(!std::isfinite(x)||!std::isfinite(y)||!std::isfinite(progress[p])){bad=true;continue;}
     double dx=x-originx,dy=y-originy;
     double ix=std::nearbyint((c*dx+s*dy-axis0)/res),iy=std::nearbyint((-s*dx+c*dy-axis0)/res);
     double cd=(ix>=0&&iy>=0&&ix<size&&iy<size)?grid[int(iy)*size+int(ix)]-padding:0.;
     if(!std::isfinite(cd)){bad=true;continue;}
     clear=std::min(clear,cd);
     int best=-1;double nearest=INFINITY;bool tie=false;tree.query(0,x,y,best,nearest,tie);
     double st=samples[best];st+=length*std::nearbyint((progress[p]-st)/length);
     if(tie||std::abs(st-progress[p])>=3.)bad=true;
     dist=std::max(dist,std::sqrt(nearest));
   }
   result[2*p]=clear-radius;result[2*p+1]=dist+radius;fallback[p]=bad;
 }
}
}
